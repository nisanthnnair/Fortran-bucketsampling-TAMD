# `free_energy_nD.bin`: the n-D free energy F(s1, ..., sn)

This file is written by `FIT GAUSS`, the default method of version 2.2. It holds

    F(s1, s_r) = F1d(s1) + ΔF(s_r | s1)      (kJ/mol)

- **s1** is the bucket CV, and **s_r** are the other CVs.
- **F1d** is the stitched 1D profile at T_ext from `free_energy_1D.dat`: column 2 (exact stitching, default) or column 5 (with `STITCH TRAPEZOID`). Its minimum is 0.
- **ΔF = −kT_ext ln p(s_r | s1)** comes from the conditional density p of the n-D histogram counts.
  - p is normalised so that Σ_r p dV_r = 1 at each s1 node.
  - Where two bucket windows share an s1 node, their counts are pooled.

For TAMD/d-AFED data, where the COLVAR holds the auxiliary variables z sampled at T_ext, this is the physical free-energy surface F(z) on the grid. It is defined up to one additive constant.

## Layout

The file uses Fortran stream access (raw bytes, no record markers) in the machine's byte order. Little-endian on x86-64 and ARM (macOS, Linux).

### Header

The header is `56 + 32*ncv` bytes.

| Offset | Type | Content |
|---|---|---|
| 0 | char[8] | magic `BRNDF001` |
| 8 | int32 | format version (1) |
| 12 | int32 | ncv |
| 16 | int32 | icv_bucket (1-based CV number of s1) |
| 20 | int32 | reserved (0) |
| 24 | float64 | T_ext (K) |
| 32 | float64 | T_phys (K) |
| 40 | float64 | fmin: the smallest F over all bins with data (subtract it for min = 0) |
| 48 | axis records | `ncv` records of 32 bytes each, in storage order (below) |
| 48 + 32*ncv | int64 | nvalues = product of all axis lengths |

### Axis record (32 bytes)

| Offset in record | Type | Content |
|---|---|---|
| 0 | int32 | cv: CV number, i.e. COLVAR column cv+1 |
| 4 | int32 | n: number of grid nodes |
| 8 | int32 | periodic: 1 if the axis is a full circle of n unique nodes (node n+1 = node 1), else 0 |
| 12 | int32 | reserved (0) |
| 16 | float64 | x0: value of node 1 |
| 24 | float64 | dx: node spacing; node j is at x0 + (j−1)·dx |

**Storage order of the axes:** first the other CVs in increasing CV number, then the bucket CV last.

### Data

`nvalues` float64 values follow the header. They are stored in column-major (Fortran) order: the first axis varies fastest and the bucket CV slowest.

The value with node indices (j_1, …, j_n), numbered from 1 in storage order, is at byte

    header + 8 * [ (j_1 − 1) + n_1·((j_2 − 1) + n_2·( … + n_{n−1}·(j_n − 1))) ]

So each s1 node is one contiguous block of `nvalues / n_bucket` values.

**NaN** marks a bin without data. It is also used for every bin of an s1 node outside the sampled range of its bucket, which has `mask = 0` in `free_energy_1D.dat`.

## Grids

- **s1 axis:** the global lattice of the bucket CV (`gmin gmax nbin`). There are nbin+1 nodes, or nbin unique nodes for a full 2π circle.
- **Other axes:** the global grid of that CV.
  - nbin+1 nodes, nearest-node binning.
  - For a torsion grid that spans 2π: nbin unique nodes, `periodic = 1`.

## Reading it

### Python

`read_nd.py` reads the file into a dict:

```python
from read_nd import read_nd
d = read_nd('free_energy_nD.bin')
F = d['F']             # numpy array, shape (n_1, ..., n_n), axes in storage order
d['axes']              # list of dicts: cv, n, periodic, x0, dx, grid (node values)
F0 = F - d['fmin']     # min = 0
```

From the command line, `python3 read_nd.py free_energy_nD.bin` prints a summary.

### Fortran

```fortran
open(newunit=u, file='free_energy_nD.bin', access='stream', form='unformatted', status='old')
read(u) magic, version, ncv, icvb, reserved, t_ext, t_phys, fmin
do k = 1, ncv
   read(u) cv(k), n(k), periodic(k), reserved, x0(k), dx(k)
end do
read(u) nvalues
allocate(f(nvalues));  read(u) f      ! f(j1 + n1*(j2-1 + ...)), bucket CV slowest
```

## Related files

- **`free_energy_1D_phys.dat`:** `s1  F_phys  sigma  mask  F_phys(2x)  F_phys(4x)`.
  - F_phys is the projection at T_phys, with minimum 0:

        F_phys(s1) = −kT_phys ln Σ_r exp(−F(s1, s_r)/kT_phys) dV_r

  - sigma is a jackknife error relative to the minimum: the `BLOCKS` jackknife of F1d and the `NDBLOCKS` jackknife of the conditional term, added in quadrature.
  - F_phys(2x) and F_phys(4x) are the **grid-sensitivity check**. They are the same projection with the other CVs' bins merged 2 and 4 at a time, aligned to F_phys at its minimum.
  - The program prints RMS(ΔF/σ) for both. It warns when the 2× value exceeds 1, which means the projection depends on the grid: the n-D histogram is too sparse, or the bins are too coarse.
- **`PRINT2D` with a list of CVs**, for example `1 3 4`. Each listed CV c gives two files, both with min 0, NaN where there is no data, and a blank line after each s1 block:
  - **`free_energy_2D_cv<c>.dat`:** `s1  s_c  F(s1,s_c)  P(s_c|s1)` at T_ext. F = F1d(s1) − kT_ext ln P(s_c|s1), where P is the bin probability.
  - **`free_energy_2D_phys_cv<c>.dat`:** `s1  s_c  F_phys(s1,s_c)  F_phys(2x)` at T_phys, with the remaining CVs integrated out at T_phys. The 2× column has those remaining CVs' bins merged 2 at a time and is aligned at the minimum. The program prints the RMS of (2x − F) over the points with F_phys < 10 kT_phys.
  - With a single remaining CV (ncv = 2) the two surfaces are identical apart from the constant.
  - `FIT SPLINE` (the original method) takes one CV only and writes `free_energy_2D.dat`.
