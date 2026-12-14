# Stage 1 results (empty C60 cage), for Lab A CVL-C60-S1 Arm I

Regenerate: `python scripts/stage1_sweep.py` (about 3 minutes). Primary route is the closed-form piecewise solution (`stage1.phase_shift_exact`); it agrees with DOP853 to better than 1e-9 rad on the full grid (`route_check.csv`).

Stage 0 Numerov engine (`numerov_convergence.csv`): errors of 1e-4 to 7e-3 rad that shrink only linearly with the step. The square well's walls fall between grid points, and uniform Numerov loses its fourth-order accuracy at a discontinuity. Fine for the delta-shell (which is placed on a grid point), not for the square well unless the walls are put on grid points. Open fix.
