[![make.fun bounty](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447) [![rank](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/Hagai17/maze-py-dec18/rank.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447) [![reward](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/Hagai17/maze-py-dec18/reward.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)

# Maze shortest path: budgeted A* over bidirectional BFS

A Python 3.13 program that reads the mazes in the single file under
`/input/` (mazes separated by one empty line; `#` wall, `.` open,
`S` start, `E` exit) and writes one answer per maze to the matching
file under `/output/`: the number of moves in a shortest
4-directional path from S to E, or -1 when E is unreachable.

## Approach

No single search is fastest on every maze shape, so each maze is
routed by cheap structural signals (wall density, sampled wall-run
length) to one of three exact searches:

- **Budgeted A\*** (Manhattan heuristic) for large, mostly-open
  grids. Heap entries are single packed integers ordered by f and
  then by deeper g first, so the search walks almost straight to E
  across open ground (about 1,300 expansions on a 632x632 open grid
  instead of flooding all 400,000 cells). A step changes f by 0
  towards E or 2 away, so neighbour priorities need no heuristic
  recomputation. An expansion budget bounds the damage when walls
  mislead the heuristic: past the budget the maze is handed to
  breadth-first search, so A\* can only waste a bounded slice.
- **A short flood from E** (at most 1,500 cells) before A\* starts,
  which proves -1 at once when E is shut in a small pocket instead
  of exploring the whole reachable grid from S first.
- **Bidirectional BFS** over a wall-padded `bytearray` for corridor
  mazes, dense walls, serpentines (detected by long sampled wall
  runs) and small grids. It expands one full level at a time,
  always the smaller frontier; the first touch between the two
  visited regions certifies the shortest distance.

A wall-free maze is answered by the Manhattan distance directly.
All searches are deterministic, use only the standard library, and
need no network.

## How to run

The grader runs `python3 -P -s main.py` with the test at
`/input/<id>.in`; the program writes `/output/<id>.out`. For a
local check, import `solve` from `main.py` and pass the file bytes.

## Tests and benchmark

Verified against the kit's three public examples (brief examples,
16 edge mazes, and the 6-maze practice test, answers
`-1 37 -1 5170 521 1341`) and cross-checked against a plain
reference BFS on 788 generated mazes of varied shape and wall
density, including no-path, adjacent S/E, single-row/column and
greedy-trap layouts.

Local timings (Python 3.13, best of 3, whole `solve()` call):
practice test 33 ms; 632x632 open grid 0.8 ms; 500x500 random walls
at 12% / 25% / 35% density 33 / 25 / 49 ms; 501x501 pillar lattice
3.7 ms; 551x551 perfect maze (path 44,576) 72 ms; 500x500
serpentine (path 61,876) 88 ms; E enclosed in an open grid 1.3 ms.
