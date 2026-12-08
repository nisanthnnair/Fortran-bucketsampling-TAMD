# Version 2.3 (2026-12-08), relative to version 2.2

- **New stitching rule `STITCH HYBRID` (FIT GAUSS):** exact increments of the fits,
  except on the two intervals that touch a node shared by two buckets. There the
  trapezoid rule is used, with the inverse-variance averaged mean force at the shared node.
  - `free_energy_1D.dat`: `s  F_exact sigma  mask  F_trap sigma  F_hybrid sigma`.
  - Keyword `STITCH EXACT` (default) | `HYBRID` | `TRAPEZOID`.
  - stdout marks the shared nodes and prints the pairwise largest differences.
- **Default unchanged (EXACT).** The exact and trapezoid columns, and all other outputs,
  are identical to version 2.2 (checked on protein test data with K = 6, 12, 24).
- **Tests:**
  - `tests/check_stitch.py`: overall error, error at the edge nodes, and the cusp
    (second difference at the edge, minus the truth's).
  - Synthetic cases with default K and K = 24 (development tree).
- **Findings:**
  - The hybrid rule removes the edge spike: on protein test data with K = 12 the cusp
    goes from -2.4/-1.9 to -1.1/-0.3 kJ/mol.
  - Its bucket-to-bucket offsets depend on K like the trapezoid rule's: the spread over
    K = 6, 12, 24 is 2.3 kJ/mol, against 0.9 for exact.
  - On synthetic data the exact rule has the lowest overall error in 10 of 12 cases.

# Version 2.2 (2026-12-08), relative to version 2.1

- **FIT GAUSS stitching:** exact (analytic) integral of the Gaussian fits,
  delta_i = F_fit(s_i) - F_fit(s_i-1) for each grid interval, from the bucket whose fit
  range contains it (inverse-variance average if several do; trapezoid fallback for
  intervals no fit covers). The trapezoid rule of version 2.1 is kept as well.
  - `free_energy_1D.dat`: `s  F_exact  sigma  mask  F_trap  sigma_trap`.
  - New keyword `STITCH EXACT` (default) | `TRAPEZOID`: the profile used for the n-D, T_phys
    and 2D outputs. With `STITCH TRAPEZOID` the outputs equal version 2.1 (to 1e-14).
  - stdout lists both profiles and their largest difference.
- **FIT SPLINE:** unchanged (trapezoid).
- **Fix:** `write_phys` compared a NaN sigma (`.or.` does not short-circuit). This was
  harmless in optimized builds, but stopped the debug build (`-ffpe-trap=invalid`).
- **Tests (development tree):** both stitched profiles were scored on synthetic data with known
  profiles.
- **Docs:** USER_MANUAL.md (sections 3.3, 4, 5, 8), FORMAT_nD.md,
  docs/methods_GAUSS_SPLINE.tex/.pdf (stitching equations, new benchmark).
