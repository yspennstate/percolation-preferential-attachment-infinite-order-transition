#!/usr/bin/env python3
"""Parameters of the percolated Polya point tree and the width L(p).

Pure Python (no third-party modules).  Usage:  python3 params.py > ../data/params.txt

For each (m, delta) it prints
  * p_c = a/(A+S) and the closed form (1.9) of Hazra, van der Hofstad and Ray,
  * lambda* = pi^2/(2 a S), d_c = a - p_c A, and the predicted L^-3 coefficient -2 lambda*/d_c,
  * the inverse p_L of the width L(p) = (pi - arccos(d/(pS)))/k, k^2 = p^2 S^2 - d^2, d = a - pA
    (equal to (pi - atan(k/d))/k when d > 0) for L = 10,...,2560 and
    the normalised error (p_L - p_c - lambda*/L^2) L^3,
  * for n = 2^22 the retention p_c + 0.6 lambda*/(log n)^2 next to p_{log n}, the retention at
    which p T_{log n} has spectral radius one, together with eta/A and the sign of d there.
"""
import math


def consts(m, delta):
    D = 2 * m + delta
    chi = (m + delta) / D
    a = chi - 0.5
    A = m * (m + delta) / D
    B = m * (m + 1 + delta) / D
    C = (m - 1) * (m + delta) / D
    S = math.sqrt(B * C)
    return dict(D=D, chi=chi, a=a, A=A, B=B, C=C, S=S)


def pc_closed(m, delta):
    # (1.9) of Hazra, van der Hofstad, Ray, arXiv:2312.14085
    return delta / (2 * (m * (m + delta) + math.sqrt(m * (m - 1) * (m + delta) * (m + 1 + delta))))


def width(p, c):
    """L(p) = (pi - atan2(k, d))/k = (pi - arccos(d/(pS)))/k, k^2 = p^2 S^2 - d^2, d = a - pA
    (requires p > p_c and k^2 > 0; d may be negative)."""
    d = c['a'] - p * c['A']
    k2 = p * p * c['S'] ** 2 - d * d
    if k2 <= 0:
        return math.inf
    k = math.sqrt(k2)
    return (math.pi - math.atan2(k, d)) / k


def p_of_L(L, c, pc):
    """Inverse of the width: the retention p_L > p_c with L(p_L) = L (bisection)."""
    lo, hi = pc, pc + 0.5 * (c['a'] / c['A'] - pc)  # hi starts with d > 0 and is doubled if needed
    while width(hi, c) > L:
        hi = pc + 2 * (hi - pc)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if width(mid, c) > L:
            lo = mid
        else:
            hi = mid
        if hi - lo < 1e-18:
            break
    return 0.5 * (lo + hi)


def main():
    pairs = [(2, 8.0), (2, 1.0), (3, 0.5), (5, 20.0), (3, 1.0)]
    for (m, delta) in pairs:
        c = consts(m, delta)
        pc = c['a'] / (c['A'] + c['S'])
        lam = math.pi ** 2 / (2 * c['a'] * c['S'])
        dc = c['a'] - pc * c['A']
        print(f"(m,delta)=({m},{delta}): chi={c['chi']:.12f} a={c['a']:.12f} A={c['A']:.12f} "
              f"B={c['B']:.12f} C={c['C']:.12f} S={c['S']:.12f}")
        print(f"  p_c=a/(A+S)={pc:.15f}   closed form (1.9)={pc_closed(m, delta):.15f}   "
              f"diff={pc - pc_closed(m, delta):.2e}")
        print(f"  lambda*={lam:.6f}  d_c={dc:.12f}  d_c-p_c*S={dc - pc * c['S']:.2e}  "
              f"-2lambda*/d_c={-2 * lam / dc:.4f}")
        for L in [10, 20, 40, 80, 160, 320, 640, 1280, 2560]:
            pL = p_of_L(L, c, pc)
            err = (pL - pc - lam / L ** 2) * L ** 3
            print(f"    L={L:5d}  p_L={pL:.15f}  (p_L-p_c-lambda*/L^2)L^3={err:.4f}  "
                  f"(p_L-p_c)L^2/lambda*={(pL - pc) * L * L / lam:.6f}")
        n = 2 ** 22
        L = math.log(n)
        pole = p_of_L(L, c, pc)
        asym = pc + 0.6 * lam / L ** 2
        print(f"  n=2^22, L=log n={L:.4f}: p_c+0.6*lambda*/L^2={asym:.5f}  p_(log n)={pole:.5f}  "
              f"(p_(log n)-p_c)(log n)^2/lambda*={(pole - pc) * L * L / lam:.5f}  "
              f"eta/A={c['a'] / c['A']:.5f}  d={c['a'] - pole * c['A']:.5f}")
        print()


if __name__ == '__main__':
    main()
