#!/usr/bin/env python3
"""Richardson extrapolation of zeta(p_L) e^{L/2} from ../data/survival_shoot.txt.

Assumes an error c_2/L^2 (the observed ratio of successive differences at L, 2L, 4L is close
to 4).  Usage: python3 extrapolate.py ../data/survival_shoot.txt
"""
import sys

blocks, cur = [], None
for line in open(sys.argv[1]):
    if line.startswith('# m='):
        cur = (line.split()[1:4], {})
        blocks.append(cur)
    elif line[0].isdigit() and cur is not None:
        f = line.split()
        cur[1][float(f[0])] = float(f[3])
for head, d in blocks:
    print(' '.join(head))
    Ls = [L for L in (80, 160, 320, 640, 1280) if L in d]
    for L1, L2, L3 in [(x, 2 * x, 4 * x) for x in Ls if 4 * x in d and 2 * x in d]:
        r = (d[L1] - d[L2]) / (d[L2] - d[L3])
        rich = d[L3] + (d[L3] - d[L2]) / 3.0
        print(f"  L={L1:g},{L2:g},{L3:g}: values {d[L1]:.6f} {d[L2]:.6f} {d[L3]:.6f}  "
              f"difference ratio {r:.3f}  Richardson(L^-2) {rich:.6f}")
