# Runs of the benchmark

All runs: 2 MPI ranks per run, both codes. Times in D^2/kappa. Each continuation (`continue_case.py`) starts from
the last temperature field of the same code; `merge_runs.py` joins the legs into `series/CASE_CODE.csv`.

| Case | Leg 1 (machine, t) | Leg 2 (Mac mini) | Leg 3 (Mac mini) | t final |
|---|---|---|---|---|
| A4 | laptop, 0 - 0.30 | | | 0.30 |
| A5 | laptop, 0 - 0.15 | | | 0.15 |
| A6 | Mac mini, 0 - 0.010 | + 0.015 | | 0.025 |
| B5 | laptop, 0 - 0.10 | + 0.10 | + 0.10 | 0.30 |
| B6 | Mac mini, 0 - 0.015 | + 0.015 | + 0.02 | 0.05 |
| C4 | laptop, 0 - 0.40 | | | 0.40 |
| C5 | laptop, 0 - 0.20 | | | 0.20 |
| C6 | Mac mini, 0 - 0.020 | + 0.03 | | 0.05 |
| D5 | laptop, 0 - 0.20 | + 0.10 | | 0.30 |
| D6 | Mac mini, 0 - 0.030 | + 0.06 | | 0.09 |

Laptop: MacBook Pro (Apple silicon); Mac mini: M4 Pro. The wall times of these runs are not a performance
comparison (other jobs ran at the same time); see `../../performance/` for that.
