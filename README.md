# bucket_reweight_nobias (version 2.3)

Free-energy profiles and surfaces from **bucket sampling (BS) with d-AFED/TAMD**:
each bucket samples a window of one collective variable (the bucket CV s1, here
held by walls), the auxiliary variables z of all CVs are sampled at T_ext, and no
other bias (no metadynamics) is applied inside the windows.

Methods (keyword `FIT`):
- `GAUSS` (default): per bucket an n-D histogram of all CVs; the 1D profile
  F_h(s1) = -kT_ext ln P_h(s1) fitted with Gaussians (weighted least squares);
  buckets stitched by the exact (analytic) integral of the fits and, for
  comparison, by the trapezoid rule of the mean forces and by a hybrid of the
  two (trapezoid only next to the bucket-edge nodes) (keyword `STITCH`), with
  block-jackknife errors. Also the n-D
  free energy, its projection at T_phys and 2D surfaces.
- `SPLINE`: the original algorithm (cubic spline of each bucket's profile,
  trapezoid stitching).

## Contents

| Path | |
|---|---|
| `bucket_reweight_nobias.f90`, `bs_*.f90`, `bs_mpi.F90` | Fortran sources |
| `run_bucket_reweight_nobias.sh` | build (OpenMP, MPI + OpenMP, debug) and run |
| `convert_cvfile.sh` | converts a d-AFED/TAMD CV file into the COLVAR layout (auxiliary variables first) |
| `read_nd.py` | Python reader of the binary n-D output (numpy) |
| `USER_MANUAL.md` | user manual: input, keywords, outputs, diagnostics, MPI, validation |
| `FORMAT_nD.md` | format of `free_energy_nD.bin` |
| `docs/methods_GAUSS_SPLINE.pdf` (`.tex`) | theory and equations of GAUSS and SPLINE |
| `example/` | 4-CV synthetic example with exact profiles and reference output |
| `tests/run_unit_tests.sh` | unit tests (parser; n-D histogram with OpenMP and MPI) |
| `tests/check_stitch.py` | compares the three stitched profiles of a run (optionally against a known truth) |
| `CHANGES.md` | changes in versions 2.2 and 2.3 |

## Quick start

Requirements: gfortran with OpenMP; for the MPI build an MPI Fortran compiler
(`mpif90`). No other libraries.

```
./run_bucket_reweight_nobias.sh build              # -> ./bucket_reweight_nobias
./bucket_reweight_nobias input.inp ROOT            # buckets in ROOT/<folder>/COLVAR

./run_bucket_reweight_nobias.sh mpi                # -> ./bucket_reweight_nobias_mpi
OMP_NUM_THREADS=2 mpirun -np 4 ./bucket_reweight_nobias_mpi input.inp ROOT

cd example && ./run_example.sh                     # example (a few seconds)
```

Main outputs: `free_energy_1D.dat` (stitched F(s1) at T_ext: `s F_exact sigma mask F_trap sigma_trap F_hybrid sigma_hybrid`),
`free_energy_1D_phys.dat` (projection at T_phys), `free_energy_nD.bin`,
`free_energy_2D_*.dat` (with `PRINT2D`). See `USER_MANUAL.md`.
