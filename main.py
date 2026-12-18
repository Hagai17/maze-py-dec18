"""Fastest maze shortest-path solver.

Reads the single input file in /input, solves every maze in it
(mazes separated by one empty line) and writes one answer per line
to the matching file in /output: the number of moves in a shortest
4-directional path from S to E, or -1 when E is unreachable.

Three exact searches share the work, chosen per maze:

* A* with the Manhattan heuristic, for large, mostly-open grids.
  Heap entries are single packed integers ordered by f, then by
  deeper g first, which walks almost straight to E across open
  ground instead of flooding every cell at the same distance.
  A step changes f by 0 (towards E) or 2 (away), so neighbour
  priorities need no heuristic recomputation.  The search runs
  under an expansion budget; a maze whose walls mislead the
  heuristic past that budget is handed to the breadth-first
  search instead, so A* can only ever waste a bounded slice.
* A short flood from E before A* starts: if E is shut in a small
  pocket, the flood proves -1 (or finds S) at once, where A*
  from S would have explored the whole reachable grid first.
* Bidirectional breadth-first search over a wall-padded
  bytearray, for corridor mazes, dense walls and small grids.
  It expands one full level at a time, always the smaller
  frontier, and stops the moment an expansion touches a cell
  the other side has visited.  If the two sides have covered
  distances da and db without touching, every S-E path is
  longer than da + db (a path of length da + db or less would
  have a cell visited from both ends), so the first touch,
  during the expansion that raises the sum by one, certifies a
  shortest path of exactly da + db + 1 moves.

A maze with no walls at all is answered by the Manhattan
distance directly.  Long straight wall runs (serpentine
corridors) are detected from a sampled block of rows and
columns and routed to breadth-first search, whose cost does
not depend on how misleading the heuristic would be.
"""

import os
from heapq import heappop, heappush

# Byte translation for the cell grid: 0 = open, 1 = wall.  The
# newline at each row end becomes a wall cell, so the grid has
# stride width + 1 and left/right steps can never wrap a row;
# extra wall rows above and below stop vertical steps leaving
# the grid.  The breadth-first search overwrites open cells
# with 2 (visited from S) and 3 (visited from E).
_CELLS = bytes.maketrans(b"#\n.SE", b"\x01\x01\x00\x00\x00")


def _bfs(state, stride, start, goal):
    """Bidirectional BFS; state is modified in place."""
    state[start] = 2
    state[goal] = 3
    front_a = [start]
    front_b = [goal]
    dist_a = 0
    dist_b = 0
    while True:
        if len(front_a) <= len(front_b):
            nxt = []
            append = nxt.append
            for pos in front_a:
                nb = pos - 1
                v = state[nb]
                if v == 0:
                    state[nb] = 2
                    append(nb)
                elif v == 3:
                    return dist_a + dist_b + 1
                nb = pos + 1
                v = state[nb]
                if v == 0:
                    state[nb] = 2
                    append(nb)
                elif v == 3:
                    return dist_a + dist_b + 1
                nb = pos - stride
                v = state[nb]
                if v == 0:
                    state[nb] = 2
                    append(nb)
                elif v == 3:
                    return dist_a + dist_b + 1
                nb = pos + stride
                v = state[nb]
                if v == 0:
                    state[nb] = 2
                    append(nb)
                elif v == 3:
                    return dist_a + dist_b + 1
            if not nxt:
                return -1
            front_a = nxt
            dist_a += 1
        else:
            nxt = []
            append = nxt.append
            for pos in front_b:
                nb = pos - 1
                v = state[nb]
                if v == 0:
                    state[nb] = 3
                    append(nb)
                elif v == 2:
                    return dist_a + dist_b + 1
                nb = pos + 1
                v = state[nb]
                if v == 0:
                    state[nb] = 3
                    append(nb)
                elif v == 2:
                    return dist_a + dist_b + 1
                nb = pos - stride
                v = state[nb]
                if v == 0:
                    state[nb] = 3
                    append(nb)
                elif v == 2:
                    return dist_a + dist_b + 1
                nb = pos + stride
                v = state[nb]
                if v == 0:
                    state[nb] = 3
                    append(nb)
                elif v == 2:
                    return dist_a + dist_b + 1
            if not nxt:
                return -1
            front_b = nxt
            dist_b += 1


def _flood_from_goal(state, stride, start, goal, cap):
    """BFS from E over a copy of state, visiting at most cap cells.

    Returns the exact distance if S is reached, -1 if E's whole
    reachable region is exhausted, or None if the cap is hit.
    """
    state = bytearray(state)
    state[goal] = 3
    front = [goal]
    dist = 0
    seen = 1
    while front:
        nxt = []
        append = nxt.append
        for pos in front:
            for nb in (pos - 1, pos + 1, pos - stride, pos + stride):
                if nb == start:
                    return dist + 1
                if state[nb] == 0:
                    state[nb] = 3
                    append(nb)
        seen += len(nxt)
        if seen > cap:
            return None
        front = nxt
        dist += 1
    return -1


def _astar(state, stride, start, goal, budget):
    """A* from S to E; None if the expansion budget runs out.

    Heap entries pack (f, -g, position) into one integer:
    f in the high bits, then 524287 - g so deeper cells pop
    first at equal f, then the position.  Positions and g stay
    below 2**19 for every maze inside the stated size bounds
    (at most 400,000 cells); the caller checks the grid fits.
    """
    er, ec = divmod(goal, stride)
    sr, sc = divmod(start, stride)
    dist = [-1] * len(state)
    dist[start] = 0
    heap = [((abs(sr - er) + abs(sc - ec)) << 38) | (524287 << 19) | start]
    push = heappush
    pop = heappop
    expansions = 0
    while heap:
        code = pop(heap)
        pos = code & 524287
        g = 524287 - ((code >> 19) & 524287)
        if pos == goal:
            return g
        if g != dist[pos]:
            continue
        expansions += 1
        if expansions > budget:
            return None
        r, c = divmod(pos, stride)
        ng = g + 1
        f = code >> 38
        base = (524287 - ng) << 19
        f_same = f << 38          # step towards E: f unchanged
        f_far = (f + 2) << 38     # step away from E: f grows by 2
        nb = pos - 1
        if state[nb] == 0 and (dist[nb] < 0 or ng < dist[nb]):
            dist[nb] = ng
            push(heap, (f_same if c > ec else f_far) | base | nb)
        nb = pos + 1
        if state[nb] == 0 and (dist[nb] < 0 or ng < dist[nb]):
            dist[nb] = ng
            push(heap, (f_same if c < ec else f_far) | base | nb)
        nb = pos - stride
        if state[nb] == 0 and (dist[nb] < 0 or ng < dist[nb]):
            dist[nb] = ng
            push(heap, (f_same if r > er else f_far) | base | nb)
        nb = pos + stride
        if state[nb] == 0 and (dist[nb] < 0 or ng < dist[nb]):
            dist[nb] = ng
            push(heap, (f_same if r < er else f_far) | base | nb)
    return -1


def _long_wall_runs(chunk, width, rows):
    """True if sampled wall runs average over 25 cells.

    Serpentine corridors are built from wall lines hundreds of
    cells long; random walls and pillar lattices average under
    2.  A block of up to 64 middle rows and 64 middle columns
    is enough to tell them apart, and a wrong guess only costs
    the bounded A* budget before breadth-first search takes
    over, never correctness.
    """
    stride = width + 1
    r0 = max(0, rows // 2 - 32)
    seg = chunk[r0 * stride:(r0 + 64) * stride]
    walls = seg.count(b"#")
    if walls:
        runs = (seg.count(b".#") + seg.count(b"S#") + seg.count(b"E#")
                + seg.count(b"\n#") + (seg[:1] == b"#"))
        if runs and walls > 25 * runs:
            return True
    c0 = max(0, width // 2 - 32)
    walls = 0
    runs = 0
    for c in range(c0, min(width, c0 + 64)):
        col = chunk[c::stride]
        walls += col.count(b"#")
        runs += (col.count(b".#") + col.count(b"S#") + col.count(b"E#")
                 + (col[:1] == b"#"))
    return bool(runs) and walls > 25 * runs


def solve(data):
    """Solve every maze in *data* (bytes); return the answer text."""
    answers = []
    for chunk in data.rstrip(b"\n").split(b"\n\n"):
        if not chunk:
            continue
        width = chunk.find(b"\n")
        if width < 0:
            width = len(chunk)
        stride = width + 1
        start = chunk.find(b"S")
        goal = chunk.find(b"E")
        sr, sc = divmod(start, stride)
        er, ec = divmod(goal, stride)
        manhattan = abs(sr - er) + abs(sc - ec)
        walls = chunk.count(b"#")
        if walls == 0:
            answers.append(str(manhattan))
            continue
        rows = chunk.count(b"\n") + 1
        cells = rows * width
        wall_row = b"\x01" * stride
        state = bytearray(wall_row + chunk.translate(_CELLS)
                          + wall_row + b"\x01")
        start += stride
        goal += stride
        answer = None
        # A* territory: large, at most 32% walls, no long wall
        # lines, and small enough for the packed heap entries.
        if (cells >= 6000 and walls * 25 <= cells * 8
                and len(state) < 524288
                and not (walls * 50 > cells
                         and _long_wall_runs(chunk, width, rows))):
            answer = _flood_from_goal(state, stride, start, goal, 1500)
            if answer is None:
                # Nearly wall-free grids should let A* finish
                # within a few times the Manhattan distance; a
                # longer search there means a barrier (a wall
                # line, a diagonal, a closed box) that breadth-
                # first search handles better, so cap it tight.
                # Denser random walls legitimately need more.
                budget = (4 * manhattan + 2000 if walls * 100 <= cells
                          else 20 * manhattan + 3000)
                answer = _astar(state, stride, start, goal, budget)
        if answer is None:
            answer = _bfs(state, stride, start, goal)
        answers.append(str(answer))
    return "\n".join(answers) + "\n"


def main():
    name = os.listdir("/input")[0]
    with open("/input/" + name, "rb") as fh:
        data = fh.read()
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open("/output/" + out_name, "w") as fh:
        fh.write(solve(data))


if __name__ == "__main__":
    main()
