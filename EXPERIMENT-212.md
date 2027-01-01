<!-- SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others. -->
<!-- SPDX-License-Identifier: BSD-3-Clause -->

# Experimental cycle checking for models without vessel caps

Based on [SimVascular/svZeroDSolver at `b56efa185d65eef4659aeb8b5ebd1966c9ef3ddc`](https://github.com/SimVascular/svZeroDSolver/commit/b56efa185d65eef4659aeb8b5ebd1966c9ef3ddc).
Thanks to aabrown100-git for reporting the empty measurement set and proposing vessel-end checks in [#212](https://github.com/SimVascular/svZeroDSolver/issues/212).

With cycle checking enabled, the base solver can accept the minimum run without comparing any values. This experiment keeps existing cap checks and Windkessel estimation. When neither applies, it checks mean pressure and flow at each distinct vessel end. Missing ends, nonfinite means and an exhausted budget raise errors. The optional `maximum_extra_cycles` defaults to 256. The fallback declines to extend runs with nonperiodic tables, even if the tables are long enough.

Each mean includes both endpoints. Change is relative to the previous mean. Two means count as zero if each is within its own summation roundoff scale (sample count × double precision epsilon × peak absolute value). Agreement of adjacent means cannot establish waveform agreement or physiological convergence.

## Reproduce the stopping check

From this checkout with a C++ compiler and [uv](https://docs.astral.sh/uv/) on a POSIX system, run

```sh
export CMAKE_COMMON_VARIABLES=-DENABLE_ASSERTIONS=ON
uv sync --no-default-groups --group dev
uv run pytest -v tests/test_cycle_to_cycle.py tests/test_convergence_history.py tests/test_io.py
```

To expose the defect, use a separate checkout of the base above, copy only `tests/test_cycle_to_cycle.py` into its tests directory, run the same setup there and run `uv run pytest -v tests/test_cycle_to_cycle.py -k 'first_passing_beat or keep_existing_cap'`.

The tests count transient integration steps independently of saved output. With a two-beat minimum, the base stopped at beat 2 in all four cases. This branch stopped at beats 4, 5 and 7 for tolerances of 5%, 1% and 0.1% in mrp089’s [four-chamber model](https://github.com/SimVascular/svZeroDSolver/pull/219), and at beat 3 for 1% in the two-Hill model. The existing-cap control stayed at beat 2.

## Known limitations

**The standalone branch can return the wrong last cycle and restart time during extension.** In a separate local comparison of both models at sampling intervals 1, 7 and 10, all 12 stopping checks passed, but only 6 of 12 signal comparisons and none of the 12 time grids matched uninterrupted runs. The clock can also affect time-dependent inputs and the stopping decision.

Only a separate integration experiment passed all 36 checks. It combined this fallback with mettavector’s [last-cycle selection](https://github.com/SimVascular/svZeroDSolver/pull/275) and the [continuous clock](https://github.com/SimVascular/svZeroDSolver/pull/277) for [mettavector’s report](https://github.com/SimVascular/svZeroDSolver/issues/276), retaining elapsed time at the saved cycle boundary before shifting to zero. Those changes are outside this branch.

I used ChatGPT and Codex to investigate the failure, develop the fallback and regression tests, run simulations, evaluate compatibility and prepare this note.
