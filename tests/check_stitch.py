#!/usr/bin/env python3
"""Compare the three stitching strategies of free_energy_1D.dat (version 2.3).

usage: check_stitch.py OUTDIR [TRUTH.dat TRUTHCOL] [--periodic]
  OUTDIR: run folder with free_energy_1D.dat and stdout.txt (shared nodes are the
          stdout profile lines marked '(shared)').
  With a truth file (truth interpolated linearly, curves aligned by the
  inverse-variance weighted mean difference):
    all   : RMS(F - truth) over the sampled nodes
    edge  : RMS(F - truth) over the shared nodes and their two neighbours
    cusp  : RMS over shared nodes e of  c_e - c_e(truth),
            c_e = F(e-1) - 2 F(e) + F(e+1)   (second difference = kink at the edge)
  Without a truth file: only the cusp c_e (truth unknown; for a smooth F, |c_e| is
  of the order of the interior second differences, printed as 'interior').
"""
import sys, math

out = sys.argv[1]
truth = sys.argv[2] if len(sys.argv) > 3 and not sys.argv[2].startswith('--') else None
tcol = int(sys.argv[3]) if truth else None
periodic = '--periodic' in sys.argv
COLS = {'exact': 1, 'trapezoid': 4, 'hybrid': 6}

rows = []
for l in open(out + '/free_energy_1D.dat'):
    if l.startswith('#') or not l.strip(): continue
    w = l.split()
    rows.append([float(v) for v in w])
s = [r[0] for r in rows]
shared = set()
for l in open(out + '/stdout.txt'):
    if l.strip().startswith('bin') and '(shared)' in l:
        shared.add(round(float(l.split('s =')[1].split()[0]), 6))
ie = [i for i, x in enumerate(s) if round(x, 6) in shared and 0 < i < len(s) - 1]

if truth:
    tx, ty = [], []
    for l in open(truth):
        if l.startswith('#') or not l.strip(): continue
        w = l.split(); tx.append(float(w[0])); ty.append(float(w[tcol]))
    P = 2 * math.pi
    def tr(x):
        if periodic: x = (x - tx[0]) % P + tx[0]
        if x <= tx[0]: return ty[0]
        if x >= tx[-1]:
            if periodic:
                return ty[-1] + (ty[0] - ty[-1]) * (x - tx[-1]) / (tx[0] + P - tx[-1])
            return ty[-1]
        lo, hi = 0, len(tx) - 1
        while hi - lo > 1:
            m = (lo + hi) // 2
            if tx[m] <= x: lo = m
            else: hi = m
        return ty[lo] + (ty[hi] - ty[lo]) * (x - tx[lo]) / (tx[hi] - tx[lo])
    T = [tr(x) for x in s]

res = []
for name, c in COLS.items():
    F = [r[c] for r in rows]; S = [r[c + 1] for r in rows]
    ok = [not math.isnan(v) for v in F]
    cusp = [F[i-1] - 2*F[i] + F[i+1] for i in ie if ok[i-1] and ok[i] and ok[i+1]]
    if truth:
        idx = [i for i in range(len(s)) if ok[i] and S[i] > 0]
        w = [1 / S[i]**2 for i in idx]
        off = sum(wi * (F[i] - T[i]) for wi, i in zip(w, idx)) / sum(w)
        e = {i: F[i] - off - T[i] for i in range(len(s)) if ok[i]}
        rall = math.sqrt(sum(v * v for v in e.values()) / len(e))
        en = sorted({j for i in ie for j in (i - 1, i, i + 1) if j in e})
        redge = math.sqrt(sum(e[j]**2 for j in en) / len(en)) if en else float('nan')
        ct = [T[i-1] - 2*T[i] + T[i+1] for i in ie if ok[i-1] and ok[i] and ok[i+1]]
        rc = math.sqrt(sum((a - b)**2 for a, b in zip(cusp, ct)) / len(cusp)) if cusp else float('nan')
        res.append(f'{name:9s} all {rall:6.3f}  edge {redge:6.3f}  cusp {rc:6.3f}')
    else:
        inner = [F[i-1] - 2*F[i] + F[i+1] for i in range(1, len(s) - 1)
                 if i not in ie and all(ok[j] for j in (i-1, i, i+1))]
        med = sorted(abs(v) for v in inner)[len(inner) // 2]
        res.append(f'{name:9s} cusp ' + ' '.join(f'{v:+6.2f}' for v in cusp) +
                   f'   (interior |2nd diff| median {med:.2f})')
print('\n'.join(res))
