# bucket_reweight_nobias, version 2.3: user manual

**New in version 2.3:** a third stitching rule, `STITCH HYBRID`. It uses exact increments, except on the two intervals next to a bucket-edge node, where it uses the trapezoid rule with the averaged mean force. All three profiles are written. The default stays `EXACT` (section 4).

**New in version 2.2:** `FIT GAUSS` stitches the buckets by the exact (analytic) integral of the Gaussian fits, and also by the trapezoid rule of version 2.1. Both profiles are written to `free_energy_1D.dat`. The keyword `STITCH` chooses which one is used for the n-D, T_phys and 2D outputs. `FIT SPLINE` is unchanged and uses the trapezoid rule.

The program reconstructs free-energy profiles and surfaces from bucket-sampling runs. Each run (bucket) samples a window of one collective variable, the **bucket CV s1**, with wall potentials keeping it inside the window. The other CVs s2…sn are sampled freely.

The program is written for TAMD/d-AFED data. There the COLVAR holds the **auxiliary variables z**, sampled at T_ext, and the walls act on z. It works the same for ordinary MD with T_ext = T_phys.

**Contents**
1. Methods
2. Build, run and test
3. Input
4. What `FIT GAUSS` computes
5. Outputs
6. Diagnostics and how to read them
7. Memory, disk mode, MPI and timing
8. Validation
9. Example: 4-CV synthetic data (`example/`)
10. Limitations

---

## 1. Methods

| `FIT` | What it does | Use it for |
|---|---|---|
| `GAUSS` (default) | 1. Per bucket, an n-D histogram of all CVs. 2. The 1D marginal F_h(s1) at T_ext. 3. A Gaussian fit of F_h, which gives the mean force. 4. Stitching of the buckets: exact integral of the fits (default) and trapezoid rule. 5. The n-D free energy, the projection at T_phys, and 2D surfaces, with error bars and a grid check. | everything |
| `SPLINE` | The original algorithm: per bucket F_h(s1) = −kT_phys ln Σ_r H_h^(T_ext/T_phys) (with T_phys = T_ext this is the marginal −kT_ext ln P_h(s1)), an interpolating cubic spline, and trapezoid stitching. No error bars. | comparison with the original method |

The theory (BS + d-AFED/TAMD) and the equations of both methods are in `docs/methods_GAUSS_SPLINE.pdf`.

## 2. Build, run and test

```
./run_bucket_reweight_nobias.sh build        # OpenMP build          -> bucket_reweight_nobias
./run_bucket_reweight_nobias.sh mpi          # MPI + OpenMP build    -> bucket_reweight_nobias_mpi
./run_bucket_reweight_nobias.sh debug        # bounds/FPE checks     -> bucket_reweight_nobias_dbg
./run_bucket_reweight_nobias.sh all          # all three

./bucket_reweight_nobias INPUT ROOT          # bucket folders are ROOT/<folder>/COLVAR
OMP_NUM_THREADS=2 mpirun -np 4 ./bucket_reweight_nobias_mpi INPUT ROOT
```

- **Requirements:** gfortran, plus Open MPI (`mpif90`) for the MPI build. No other libraries.
- **Same results:** every build and every number of processes gives the same results, byte for byte. Only process 0 prints and writes the text files.

**Tests**

| Command | What it checks |
|---|---|
| `tests/run_unit_tests.sh` | number parser; n-D histogram in memory/disk mode, OpenMP and MPI on 1, 2 and 4 ranks (needs `mpif90`, `mpirun`) |
| `example/run_example.sh` | the 4-CV example of section 9; compare with `example/reference_output/` |
| `tests/check_stitch.py RUN [truth col]` | compares the exact, trapezoid and hybrid profiles of a run, e.g. `python3 tests/check_stitch.py example/run_fine example/truth_1D.dat 2` (truth column counted from 0) |

## 3. Input

### 3.1 COLVAR

Each line is `time  cv_1 … cv_ncv`.
- Lines starting with `#`, `#` comments at the end of a line, and blank lines are skipped.
- Frame k is the k-th data line.

**TAMD/d-AFED: use the auxiliary variables.** For a file with columns `time S_1 s_1 S_2 s_2 …` (S = scaled auxiliary, s = physical CV), run:

```
./convert_cvfile.sh CV.file COLVAR  scale_1 ... scale_n
```

This writes `time z_1 … z_n s_1 … s_n` with z = S/scale. The program reads columns 2…ncv+1, which are the z.

### 3.2 Input file

```
3                      # nbucket
4                      # ncv
0 0 0 0                # iwrap(1:ncv)   1 = torsion (period 2*pi)
2                      # icv_bucket     the CV with the bucket bias (s1)
300.0  1000.0          # T_phys  T_ext (K)
0.3  1.0   70          # global grid of CV1:  gmin gmax nbin   (-pi / pi allowed)
0.0  0.7   70          # CV2 (bucket CV)
0.22 2.2  100          # CV3
0.22 2.2  100          # CV4
B1                     # bucket 1: folder (ROOT/B1/COLVAR)
0.0  0.247             #   window on the bucket CV (snapped onto its grid)
1  -1                  #   t_min t_max  (frames; t_max < 0: to the end)
0  0                   #   unused
B2
...
FIT GAUSS              # optional keywords, any order (section 3.3)
PRINT2D
1 3 4
```

**Rules**
- The windows must tile the global grid of the bucket CV: each window's upper edge is the next one's lower edge, and the last window ends at gmax.
- Grid nodes are at gmin + j·(gmax−gmin)/nbin. A frame goes to its nearest node.
- A torsion grid spanning 2π has nbin unique nodes, with +π the same as −π.
- **The grids of the other CVs** decide where the n-D histogram, the 2D surfaces and the T_phys projection are defined. They should cover the sampled range (section 6.3). Their resolution matters for the T_phys projection (section 6.2). They have no effect on the 1D profile at T_ext.

### 3.3 Keywords

All keywords are optional and case-insensitive, one per line, after the buckets.

| Keyword | Default | Meaning |
|---|---|---|
| `FIT GAUSS [K [r]]` | `GAUSS`, K = sampled window nodes/2, r = 1.2 | Gaussian fit of each bucket's F_h(s1): K spacings over the fit range, width r × spacing |
| `FIT SPLINE` | | the original method (section 1) |
| `STITCH EXACT`, `HYBRID` or `TRAPEZOID` | `EXACT` | `FIT GAUSS`: which stitched profile is used for the n-D, T_phys and 2D outputs (section 4). All three are always written to `free_energy_1D.dat` |
| `PRINT2D` + next line `c1 c2 …` | none | 2D surfaces of s1 with each listed CV (`FIT SPLINE`: one CV) |
| `BLOCKS n` | 10 | time blocks for the jackknife errors of the 1D profiles (≥ 2) |
| `NDBLOCKS n` | 10 | time blocks kept in the n-D histogram, for the error of the T_phys projection (≥ 1). Memory grows in proportion; with 1, σ(F_phys) holds only the error of F1d |
| `MEMLIMIT x` | half the free memory / processes on the node | memory budget in GB per process. A larger histogram switches to disk mode |
| `SCRATCH dir` | ROOT | directory of the disk-mode scratch files. It must be visible to all MPI processes |

## 4. What `FIT GAUSS` computes

1. **n-D histogram per bucket.**
   - Counts are made on the window nodes of s1 times the global grids of the other CVs, kept per time block (`NDBLOCKS`).
   - A frame inside the window but outside another CV's grid counts in step 2 but not in the n-D histogram (section 6.3).
2. **1D marginal at T_ext:** P_h(s1) = frames per node / (all frames × ds), and F_h = −kT_ext ln P_h.
   - **Node error σ_F:** block jackknife over `BLOCKS`, but never below the counting error kT/√n.
   - A node empty in some block is left out of the fit.
3. **Gaussian fit:** a weighted least-squares fit of F_h with Gaussians, or von Mises functions for a full torsion circle.
   - It covers only the window's sampled nodes, from the first to the last node with data. Nodes outside get `mask = 0`.
   - The mean force dF/ds1 comes analytically from the fit. Each jackknife sample is refitted.
4. **Stitching**, three ways. All are written to `free_energy_1D.dat`.
   - **Exact (default, `STITCH EXACT`):** the mean force is the derivative of the fit, so its integral over a grid interval is exactly F_fit(s_i) − F_fit(s_i−1). Within a bucket the profile is therefore the fitted curve itself. Windows share only their edge node, so consecutive buckets are joined there.
     - If windows overlap, the increments of the fits covering an interval are averaged with inverse-variance weights.
     - An interval that no fit covers (a gap between sampled ranges) falls back to the trapezoid rule, with a warning.
     - No mean force is used, including at the window ends, where a fit's derivative is least certain.
   - **Trapezoid (`STITCH TRAPEZOID`):** trapezoid integration of the mean forces at the grid nodes. Where two windows share a node (bucket edges, and the ±π seam), the two fits' mean forces are averaged with inverse-variance weights.
   - **Hybrid (`STITCH HYBRID`, version 2.3):** exact increments, except on the two intervals that touch a node shared by two buckets. There the trapezoid rule is used, with the inverse-variance averaged mean force at the shared node.
     - **Effect:** it removes the one-node spike of the exact profile at the edges.
     - **Cost:** the offset between buckets then rests on the window-end mean forces again, so it depends on K just like the trapezoid rule.
     - **Tests:** on synthetic data with known profiles, the exact rule had the lowest overall error in 10 of 12 cases. `tests/check_stitch.py` compares the three profiles of a run (overall error, error at the edges, and the cusp at the edge nodes).
   - **Difference between the rules:** the trapezoid error grows with the curvature of F and with K. stdout prints the largest differences between the profiles and marks the shared nodes.
   - **Errors:** block jackknife (each block's fits stitched the same way), relative to the minimum. This gives F1d(s1) at T_ext.
   - **Periodic bucket CV:** the loop sum of the increments is spread evenly so that F closes.
5. **n-D free energy:** F(s1, s_r) = F1d(s1) − kT_ext ln p(s_r | s1).
   - p is the conditional density of the n-D counts, normalised by all frames at that s1 node.
   - At a node shared by two windows, the counts of both buckets are pooled. The conditional does not depend on the bucket bias.
   - For TAMD this is the physical free energy F(z) on the grid.
6. **Projection at T_phys:** F_phys(s1) = −kT_phys ln Σ_r exp(−F(s1, s_r)/kT_phys) dV_r.
   - **Error:** the jackknife of F1d (`BLOCKS`) and of the conditional term (`NDBLOCKS`), added in quadrature.
   - **Grid check:** the same projection with the other CVs' bins merged 2× and 4×.
7. **2D surfaces** (with `PRINT2D`), for each listed CV c:
   - F(s1, s_c) at T_ext.
   - F_phys(s1, s_c) at T_phys, with the remaining CVs integrated out at T_phys from the full n-D histogram. This comes with a 2× grid check.

## 5. Outputs

All profiles and surfaces are in kJ/mol with minimum 0. NaN marks a point without data. In 2D files a blank line follows each s1 block, for gnuplot.

| File | Columns |
|---|---|
| `free_energy_1D.dat` | `s1  F_exact  sigma  mask  F_trap  sigma_trap  F_hybrid  sigma_hybrid` at T_ext: exact, trapezoid and hybrid stitching; mask 0 = no data |
| `free_energy_1D_phys.dat` | `s1  F_phys  sigma  mask  F_phys(2x)  F_phys(4x)` at T_phys |
| `free_energy_nD.bin` | F(s1,…,sn), float64, binary; see `FORMAT_nD.md` and `read_nd.py` |
| `free_energy_2D_cv<c>.dat` | `s1  s_c  F  P(s_c|s1)` at T_ext |
| `free_energy_2D_phys_cv<c>.dat` | `s1  s_c  F_phys  F_phys(2x)` at T_phys |
| `<folder>/free_energy_bucket.dat` | `s1  P_h  F_h  sigma_F  F_fit  used` (bucket h, T_ext) |
| `<folder>/gradients.dat` | `s1  F_fit  dF/ds1` |
| stdout | input summary, per-bucket fit report, profiles, grid check, warnings |

`FIT SPLINE` writes the original files: `free_energy_1D.dat` (s, F), `free_energy_2D.dat`, and the bucket files.

Reading the n-D file in Python:

```python
from read_nd import read_nd
d = read_nd('free_energy_nD.bin')     # d['F'][i_other..., i_s1], d['axes'], d['fmin']
```

## 6. Diagnostics and how to read them

### 6.1 Per-bucket fit (stdout)

The report shows K, the fit range, the nodes used, and χ²/dof.
- **χ²/dof ≫ 1** (warning above 3): the fit misses F_h; increase K.
- **χ²/dof ≪ 1** is normal for strongly correlated data. Neighbouring nodes' errors are then correlated, and a smooth fit leaves small residuals. On such data χ² does not tell you how to choose K; the jackknife errors of the stitched profile are the reliable measure.

### 6.2 Grid check of the T_phys projection

The projection raises histogram counts to the power T_ext/T_phys, 3.3 for 1000 K / 300 K. That creates two opposite errors:
- **Too few frames per bin** (fine grids): lucky bins dominate, and F_phys comes out too low where bins are sparse.
- **Too wide bins** (coarse grids): structure inside a bin is lost, and F_phys comes out too high where the distribution is narrow.

The program therefore recomputes F_phys with the other CVs' bins merged 2× and 4× (columns `F_phys(2x)` and `F_phys(4x)`). It prints RMS(ΔF/σ), and warns when the 2× value exceeds 1.

| What you see | Meaning |
|---|---|
| 2× ≈ 4× ≈ fine, within σ | the projection does not depend on the grid |
| drift from fine to coarse | sparse bins: use coarser grids for the other CVs |
| fine ≈ 2×, then 4× differs | the 4× bins are too wide; the fine grid is fine |
| warning on every grid | no grid is free of bias; treat F_phys as uncertain beyond σ |

**Limit of the check:** agreement between grids is necessary, not sufficient. A region of the other CVs that was never sampled at some s1 is missing on every grid.

For the 2D surfaces the program prints RMS(F(2x) − F) over the points with F_phys < 10 kT_phys.

### 6.3 Frames outside the grids of the other CVs

The program reports how many frames are inside the window but outside another CV's grid. Above 0.1% it warns.
- These frames count in the 1D profile, which is therefore unbiased.
- They are missing from the n-D surface, the 2D surfaces and F_phys. Widen those grids.

### 6.4 Unsampled nodes

A node outside its bucket's sampled range has `mask = 0` and F = NaN, and carries no mean force. If such a node lies between sampled nodes, the program warns: F across it is not determined.

## 7. Memory, disk mode, MPI and timing

**Memory.**
- The n-D histogram of a bucket needs (window nodes) × (product of the other CVs' grid nodes) × `NDBLOCKS` × 4 bytes. For example, 26 s1 nodes and three other CVs with 71, 101 and 101 nodes: 26 × 71 × 101 × 101 × 10 × 4 B ≈ 0.75 GB.
- When this and the MPI exchange do not fit in `MEMLIMIT`, the program uses **disk mode**:
  1. Each frame's bin index goes to scratch files, per slab of s1 nodes.
  2. Each slab is then built in turn, and its scratch files are deleted.
- Disk mode gives identical results. `NDBLOCKS 1` cuts the memory 10×.

**MPI.**
- Every process reads its own part of each COLVAR file and histograms it.
- The s1 nodes are divided among the processes. Each process builds and writes the n-D blocks of its own nodes.
- Use ranks × threads ≤ cores.

**Timing** on 3 buckets × 12M frames, 4 CVs, `PRINT2D 1 3 4`, on 8 cores:

| Run | Wall time (s) |
|---|---|
| OpenMP 1 / 2 / 4 / 8 threads | 31.7 / 23.0 / 18.5 / 17.4 |
| MPI 2 × 4 / 4 × 2 / 8 × 1 | 13.0 / 8.6 / 7.8 |

## 8. Validation

All synthetic data have exactly known profiles. "Coverage" is the share of nodes where the truth is within 2σ; "ratio" is RMS(error) / RMS(σ).

| Case | Result |
|---|---|
| 1 CV (double well, TAMD) | 1D: coverage 92–99%, ratio 1.06–1.08 |
| 2 CVs (torsions, T_ext 1500 K) | 1D: 100%. n-D surface equals the truth within counting noise. F_phys: 100% |
| 3 CVs, 72³ bins, 200k frames/bucket | F_phys biased (1.6 kJ/mol, check warns). With 12 bins per other CV: 0.38 kJ/mol, 93% |
| 4 CVs, 300k independent frames/bucket | F1d: 88%. F_phys with 40 / 20 / 10 bins: 1.14 / 0.42 / 0.33 kJ/mol, ratio 5.3 / 2.1 / 1.7; the check warns on all three. 2D: 1.0 / 0.4 / 0.3–0.6 kJ/mol |
| 4 CVs, correlated (about 600 independent samples/bucket) | F_phys error about 2 kJ/mol, ratio 1.05–1.13, coverage 90–96%; the check passes (0.3–0.8). 2D: 1.1–1.5 kJ/mol |

**Reading of these results:**
- With many independent samples, the bias of the histogram projection exceeds its statistical error, and the check catches it.
- With strongly correlated data, as in typical MD, the statistical error dominates, and the error bars are reliable.

**Exact vs. trapezoid stitching (version 2.2)**: F1d at T_ext against the truth, RMS(F − truth) in kJ/mol:

| Case | default K: exact / trapezoid | K = 24: exact / trapezoid |
|---|---|---|
| 1 CV, double well (A) | 0.29 / 0.32 | 0.35 / 0.50 |
| 1 CV, TAMD (C) | 0.75 / 0.85 | 0.66 / 0.85 |
| 2 CVs, torsions (D) | 0.12 / 0.13 | 0.15 / 0.21 |
| 3 CVs (D3) | 0.18 / 0.21 | 0.22 / 0.39 |
| 4 CVs, iid / correlated | 0.16 / 0.16, 2.51 / 2.64 | |

The exact stitching is more accurate in every case, and much less sensitive to K. With the trapezoid rule a large K overfits the mean force at the window ends.

## 9. Example: 4-CV synthetic data (`example/`)

Synthetic BS + d-AFED data with an exactly known free energy (generator: `example/make_4d.py`, which needs numpy):
- F(z) = f1(z1) + g2(z1, z2) + g3(z1, z3) + g4(z1, z4), sampled at T_ext = 1000 K; T_phys = 300 K.
- z1 is the bucket CV, with 3 buckets: [0, 0.35], [0.35, 0.70] and [0.70, 1.0].
- 100 000 independent frames per bucket (`w1/COLVAR.gz` …, unpacked by the run script).
- Exact profiles: `truth_1D.dat` (`z1  F_phys  F_ext`) and `truth_2D_cv<k>.dat`.

```
cd example
./run_example.sh          # builds if needed; runs input_coarse.inp and input_fine.inp
gnuplot plot_example.gp   # example_F1d.png: both runs against the exact profiles
```

The two inputs differ only in the grids of the other CVs: bins 0.1 wide (`input_coarse.inp`) or 0.05 wide (`input_fine.inp`).

**Results** (`reference_output/`):

| | RMS error vs. exact | RMS σ | within 2σ | 2× grid check |
|---|---|---|---|---|
| F1d at T_ext, exact stitching (both inputs) | 0.17 kJ/mol | 0.22 | 98% | — |
| F1d at T_ext, trapezoid stitching (both inputs) | 0.18 kJ/mol | 0.24 | 96% | — |
| F1d at T_ext, hybrid stitching (both inputs) | 0.17 kJ/mol | 0.23 | 98% | — |
| F_phys, bins 0.1 | 0.34 kJ/mol | 0.35 | 96% | 4.4 (warns) |
| F_phys, bins 0.05 | 0.59 kJ/mol | 0.36 | 78% | 1.6 (warns) |

**How to read this:**
- The 1D profile at T_ext does not depend on the grids of the other CVs. Here the three stitching rules agree within σ; they differ by at most 0.49 kJ/mol (exact vs. trapezoid). At the two bucket edges, `tests/check_stitch.py` gives a cusp error of 0.07 kJ/mol for exact and 0.14 for trapezoid and hybrid.
- With 0.05-wide bins, the T_phys projection is slightly biased by sparse bins. With 0.1-wide bins it agrees with the exact profile within σ.
- The grid check warns for both inputs. For the coarse input, the merged bins (0.2 and 0.4 wide) are too wide for the narrow distributions of z2…z4, which is a stronger case of the "fine ≈ 2×, then 4× differs" row in section 6.2. Always compare more than one grid, as done here.

## 10. Limitations

- **Histogram projection.** The T_phys projection and the 2D T_phys surfaces come from histogram counts. Their accuracy is limited by how many independent visits each bin gets, as described in section 6.2. The jackknife errors do not include the bias; the grid check is there to expose it.
- **Window bias.** The 1D profile assumes the bucket bias is zero inside each window, with the walls outside it, as in the original method. Walls that reach into a window bias the profile near that edge.
- **No bias inside the windows.** The program is for bucket sampling with d-AFED/TAMD (or plain MD with T_ext = T_phys). Frame weights from metadynamics or other biases are not supported.
