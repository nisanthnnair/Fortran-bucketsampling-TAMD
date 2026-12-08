#!/usr/bin/env python3
"""4-CV synthetic bucket data with a known free energy (version 2.1, task 5).

    F(z) = f1(z1) + g2(z1, z2) + g3(z1, z3) + g4(z1, z4)          (kJ/mol)

z1 is the bucket CV (3 buckets with quartic walls, as in the user's runs);
z2, z3, z4 are independent given z1, with z1-dependent shapes:
    g2: harmonic well whose centre and stiffness move with z1
    g3: double well whose asymmetry changes with z1
    g4: harmonic well whose width changes strongly with z1 (entropy)
so the projection at T_phys differs from the one at T_ext.  The truth needs
only 1D integrals (conditional independence):
    F_T(z1)      = f1 - kT sum_k ln int exp(-g_k/kT) dz_k
    F_T(z1, zk)  = f1 + g_k - kT sum_{j != k} ln int exp(-g_j/kT) dz_j

Sampling of z at T_ext with the bucket walls on z1:
    iid : independent draws (z1 from its T_ext marginal x wall factor, then
          z_k | z1 by inverse CDF)
    corr: Metropolis random walk (many short chains), correlated frames

Output (default tests/synthetic4d/<variant>/):
    w1/COLVAR w2/COLVAR w3/COLVAR      time z1 z2 z3 z4
    input_<nb>.inp                      program input, other CVs with nb bins
    truth_1D.dat                        z1  F_phys  F_ext            (min 0)
    truth_2D_cv<k>.dat                  z1  zk  F_phys(z1,zk)        (min 0)

usage: make_4d.py [--variant iid|corr|all] [--outdir DIR] [--seed S]
"""
import argparse
import os

import numpy as np

KB = 8.314472e-3
T_PHYS, T_EXT = 300.0, 1000.0
WINDOWS = [(0.0, 0.35), (0.35, 0.70), (0.70, 1.0)]
WALL_OFF, WALL_K = 0.02, 1.0e7              # walls start 0.02 beyond the window edge
ZLO, ZHI = -0.2, 1.2                          # range of the generator grids (z2..z4)


def f1(z1):
    x = 2.0 * z1 - 1.0
    return 40.0 * x**4 - 30.0 * x**2 + 4.0 * x


def g(k, z1, z):
    if k == 2:
        mu = 0.3 + 0.4 * z1
        kap = 400.0 + 800.0 * z1
        return 0.5 * kap * (z - mu) ** 2
    if k == 3:
        a = 6.0 * (z1 - 0.5)
        return 8.0 * ((z - 0.5) ** 2 / 0.04 - 1.0) ** 2 + a * (z - 0.5) / 0.2
    if k == 4:
        kap = 150.0 * np.exp(4.0 * z1)
        return 0.5 * kap * (z - 0.5) ** 2
    raise ValueError(k)


def wall(z1, h):
    a, b = WINDOWS[h]
    w = np.zeros_like(z1)
    lo, hi = a - WALL_OFF, b + WALL_OFF
    if h > 0:
        w += np.where(z1 < lo, WALL_K * (z1 - lo) ** 4, 0.0)
    if h < len(WINDOWS) - 1:
        w += np.where(z1 > hi, WALL_K * (z1 - hi) ** 4, 0.0)
    return w


ZG = np.linspace(ZLO, ZHI, 4001)              # quadrature grid of z2..z4
DZ = ZG[1] - ZG[0]


def lnint(k, z1, kt):
    """ln int exp(-g_k(z1, z)/kT) dz for each z1 (vector)."""
    e = -g(k, z1[:, None], ZG[None, :]) / kt
    m = e.max(axis=1, keepdims=True)
    return (m[:, 0] + np.log(np.exp(e - m).sum(axis=1) * DZ))


def f_proj(z1, kt):
    return f1(z1) - kt * sum(lnint(k, z1, kt) for k in (2, 3, 4))


def write_truth(out):
    z1 = np.linspace(-0.05, 1.05, 1101)
    fp, fe = f_proj(z1, KB * T_PHYS), f_proj(z1, KB * T_EXT)
    with open(os.path.join(out, 'truth_1D.dat'), 'w') as f:
        f.write(f'# z1  F_phys (T = {T_PHYS})  F_ext (T = {T_EXT}); projections over z2..z4, min 0\n')
        for a, b, c in zip(z1, fp - fp.min(), fe - fe.min()):
            f.write(f'{a:.6f} {b:.8f} {c:.8f}\n')
    kt = KB * T_PHYS
    z1 = np.linspace(-0.05, 1.05, 221)
    zk = np.linspace(-0.1, 1.1, 241)
    for k in (2, 3, 4):
        rest = sum(lnint(j, z1, kt) for j in (2, 3, 4) if j != k)
        F = f1(z1)[:, None] + g(k, z1[:, None], zk[None, :]) - kt * rest[:, None]
        F -= F.min()
        with open(os.path.join(out, f'truth_2D_cv{k}.dat'), 'w') as f:
            f.write(f'# z1  z{k}  F_phys(z1, z{k}) (T = {T_PHYS}, z_j integrated out), min 0; '
                    f'{len(z1)} x {len(zk)}\n')
            for i, a in enumerate(z1):
                for j, b in enumerate(zk):
                    f.write(f'{a:.6f} {b:.6f} {F[i, j]:.8f}\n')


def sample_cond(k, z1, rng, kt):
    """z_k | z1 by inverse CDF on the quadrature grid (vectorised over frames)."""
    out = np.empty_like(z1)
    for i0 in range(0, len(z1), 2000):
        zz = z1[i0:i0 + 2000]
        e = -g(k, zz[:, None], ZG[None, :]) / kt
        e -= e.max(axis=1, keepdims=True)
        c = np.cumsum(np.exp(e), axis=1)
        c /= c[:, -1:]
        u = rng.random(len(zz))
        idx = np.array([np.searchsorted(c[j], u[j]) for j in range(len(zz))])
        idx = np.clip(idx, 1, len(ZG) - 1)
        c0 = c[np.arange(len(zz)), idx - 1]
        c1 = c[np.arange(len(zz)), idx]
        t = np.where(c1 > c0, (u - c0) / np.maximum(c1 - c0, 1e-300), 0.5)
        out[i0:i0 + 2000] = ZG[idx - 1] + t * DZ
    return out


def sample_iid(h, n, rng):
    kt = KB * T_EXT
    a, b = WINDOWS[h]
    z1g = np.linspace(a - 0.15, b + 0.15, 30001)
    fe = f_proj(z1g, kt) + wall(z1g, h)
    p = np.exp(-(fe - fe.min()) / kt)
    c = np.cumsum(p);  c /= c[-1]
    z1 = np.interp(rng.random(n), c, z1g)
    zs = [z1] + [sample_cond(k, z1, rng, kt) for k in (2, 3, 4)]
    return np.column_stack(zs)


def energy(z, h):
    return (f1(z[:, 0]) + g(2, z[:, 0], z[:, 1]) + g(3, z[:, 0], z[:, 2])
            + g(4, z[:, 0], z[:, 3]) + wall(z[:, 0], h))


def sample_corr(h, n, rng, nchain=100):
    """Metropolis at T_ext; nchain chains of n/nchain frames, concatenated."""
    kt = KB * T_EXT
    start = sample_iid(h, nchain, rng)                  # equilibrium starting points
    steps = np.array([0.004, 0.006, 0.02, 0.006])       # small steps -> long correlation
    nper = n // nchain
    z = start.copy();  e = energy(z, h)
    traj = np.empty((nchain, nper, 4))
    for t in range(nper):
        trial = z + steps * rng.standard_normal(z.shape)
        et = energy(trial, h)
        acc = rng.random(nchain) < np.exp(-(et - e) / kt)
        z[acc] = trial[acc];  e[acc] = et[acc]
        traj[:, t, :] = z
    return traj.reshape(nchain * nper, 4)


def write_inputs(out):
    for nb in (40, 20, 10):
        with open(os.path.join(out, f'input_{nb}.inp'), 'w') as f:
            f.write('3\n4\n0 0 0 0\n1\n'
                    f'{T_PHYS}  {T_EXT}\n'
                    '0.0  1.0  50\n'
                    f'0.0  1.0  {nb}\n-0.2  1.2  {int(round(1.4 * nb))}\n0.0  1.0  {nb}\n')
            for h, (a, b) in enumerate(WINDOWS):
                f.write(f'w{h + 1}\n{a}  {b}\n1  -1\n0  0\n')
            f.write('PRINT2D\n2 3 4\n')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--variant', default='all', choices=['iid', 'corr', 'all'])
    ap.add_argument('--outdir', default=os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                     'synthetic4d'))
    ap.add_argument('--seed', type=int, default=4)
    ap.add_argument('--n-iid', type=int, default=300000)
    ap.add_argument('--n-corr', type=int, default=1000000)
    args = ap.parse_args()
    for var in (['iid', 'corr'] if args.variant == 'all' else [args.variant]):
        out = os.path.join(args.outdir, var)
        rng = np.random.default_rng(args.seed + (0 if var == 'iid' else 1000))
        for h in range(3):
            d = os.path.join(out, f'w{h + 1}');  os.makedirs(d, exist_ok=True)
            z = sample_iid(h, args.n_iid, rng) if var == 'iid' else sample_corr(h, args.n_corr, rng)
            with open(os.path.join(d, 'COLVAR'), 'w') as f:
                for t, r in enumerate(z, 1):
                    f.write(f'{t} {r[0]:.8f} {r[1]:.8f} {r[2]:.8f} {r[3]:.8f}\n')
            print(f'{var}: bucket {h + 1}: {len(z)} frames')
        write_truth(out)
        write_inputs(out)
        print(f'{var}: written to {out}')


if __name__ == '__main__':
    main()
