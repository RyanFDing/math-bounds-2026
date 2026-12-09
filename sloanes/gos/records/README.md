# Records (score.py confirmed; SOTA re-fetched from board, PR heads 1-23, loopstudioapp/science before logging)
| cell | ours | SOTA (source) | diff | command | time |
|---|---|---|---|---|---|
| 6x48 | 0.462046405575745 | 0.462049526402379 (science results/004 .../6x48_lpcl.txt, 28 Nov) | -3.12e-06 | `search.py hop 6 48 900 1` (basin hop from incumbent, 1-3 vectors replaced/relocated, LSE L-BFGS ramp + SLP) | 2026-12-05 ~17:19 PST |
| 6x48 | 0.440958551844578 (~sqrt(7)/6 = 0.440958551844098; 129 orthogonal pairs, 630 active pairs) | 0.462049526402379 (science 6x48_lpcl.txt) | -2.109e-02 | `search.py sym 6 48 900 2` (cyclic-group-orbit start, trial 99 of 2938; group info m,s,r not logged for the winner) then `slp()` | 2026-12-05 ~17:35 PST |
(The first 6x48 row, 0.462046405576, is superseded by this one.)
| 6x47 | 0.440958551844344 | 0.459008212990366 (science 6x47_lpcl.txt) | -1.805e-02 | `derive.py` (greedy deletion from the 6x48 record, LSE+SLP polish) | 2026-12-05 ~17:45 PST |
| 6x46 | 0.440958551844346 | 0.45540758561855 (science 6x46_lpcl.txt) | -1.445e-02 | same | same |
| 6x45 | 0.440958551844425 | 0.450349808502195 (science 6x45_lpcl.txt) | -9.39e-03 | same | same |
| 6x44 | 0.44095855184442 | 0.445897110672901 (PR#17 6x44_grai.txt) | -4.94e-03 | same | same |
All rows: sources re-fetched (board main, PR heads 1-23, science main) before logging; SOTA numbers unchanged.
| 6x49 | 0.462900140287 | 0.465679270309694 (science 6x49_lpcl.txt) | -2.78e-03 | `search.py nbr 6 49 600 3` (6x48 record + best-fit vector, LSE+SLP) | 2026-12-05 ~18:00 PST |
| 6x41 | 0.428957372232582 | 0.429327051575775 (PR#14 6x41_sol.txt; board 0.430549869) | -3.70e-04 | `search.py sym 6 41 420 9` | 2026-12-05 ~18:57 PST |
