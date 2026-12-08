/* Survival probability zeta(p) of the percolated Polya point tree PPT(m,delta),
 * computed by shooting, and the normalised quantity zeta(p) * exp(L(p)/2).
 *
 * Log-age x = -log(age) in [0,inf), 0 = youngest.  With s_O, s_Y the survival
 * probabilities of the cluster of a node of type O / Y at log-age x,
 *   J(x) = int_0^inf chi e^{-chi u} s_O(x+u) du      (older children, ages x+Exp(chi)),
 *   I(x) = p(1-chi) int_0^x e^{(1-chi)(x-y)} s_Y(y) dy (younger children, mixed Poisson),
 *   1-s_O = (1-pJ)^m     (1+I)^{-(m+delta+1)},
 *   1-s_Y = (1-pJ)^{m-1} (1+I)^{-(m+delta)},
 *   1-s_R = (1-pJ)^m     (1+I)^{-(m+delta)}        (root),
 *   zeta  = int_0^inf e^{-x} s_R(x) dx.
 * Differentiating gives the ODE system
 *   J' = chi (J - s_O(J,I)),   I' = (1-chi)(I + p s_Y(J,I)),   I(0) = 0,
 * and the survival solution is the one with J -> 1.  We bisect on log J(0):
 * a trajectory with J > 1 (or J' > 0 while J > s_O near J=1) is "too high", one with J < 0 "too low".
 * Classical RK4 with step h; zeta accumulated with the same steps (Simpson-type via RK on z' = e^{-x}s_R).
 *
 * Usage: survival m delta h L1 L2 ...   (prints L, p_L, zeta, zeta*e^{L/2})
 * Pure C99, no dependencies:  cc -O2 -o survival survival.c -lm
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

static int M; static double DEL, CHI, P;

static void rhs(double x, const double *y, double *dy, double *sO_out)
{
    double J = y[0], I = y[1];
    /* log1p/expm1 keep full relative precision when J and I are tiny */
    double pj = P * J; if (pj > 1.0 - 1e-300) pj = 1.0 - 1e-300;
    double lq = log1p(-pj), l1 = log1p(I > -0.999999 ? I : -0.999999);
    double sO = -expm1(M * lq - (M + DEL + 1.0) * l1);
    double sY = -expm1((M - 1) * lq - (M + DEL) * l1);
    double sR = -expm1(M * lq - (M + DEL) * l1);
    dy[0] = CHI * (J - sO);
    dy[1] = (1.0 - CHI) * (I + P * sY);
    dy[2] = exp(-x) * sR;
    if (sO_out) *sO_out = sO;
}

/* returns +1 if too high, -1 if too low; *zeta gets the accumulated integral */
static int shoot(double J0, double h, double xmax, double *zeta)
{
    double y[3] = {J0, 0.0, 0.0}, k1[3], k2[3], k3[3], k4[3], t[3], sO;
    double x = 0.0;
    int i;
    while (x < xmax) {
        rhs(x, y, k1, &sO);
        for (i = 0; i < 3; i++) t[i] = y[i] + 0.5 * h * k1[i];
        rhs(x + 0.5 * h, t, k2, NULL);
        for (i = 0; i < 3; i++) t[i] = y[i] + 0.5 * h * k2[i];
        rhs(x + 0.5 * h, t, k3, NULL);
        for (i = 0; i < 3; i++) t[i] = y[i] + h * k3[i];
        rhs(x + h, t, k4, NULL);
        for (i = 0; i < 3; i++) y[i] += h / 6.0 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
        x += h;
        *zeta = y[2];
        if (y[0] > 1.0) return +1;
        if (y[0] < 0.0) return -1;
    }
    /* undecided: use the sign of J - s_O at the end */
    rhs(x, y, k1, &sO);
    *zeta = y[2] + exp(-x);
    return (k1[0] > 0) ? +1 : -1;
}

/* width L(p) = (pi - atan2(k,d))/k */
static double Aco, Bco, Cco, Sco, aco;
static double width(double p)
{
    double d = aco - p * Aco, k2 = p * p * Sco * Sco - d * d;
    if (k2 <= 0) return INFINITY;
    double k = sqrt(k2);
    return (M_PI - atan2(k, d)) / k;
}

int main(int argc, char **argv)
{
    if (argc < 5) { fprintf(stderr, "usage: %s m delta h L...\n", argv[0]); return 1; }
    M = atoi(argv[1]); DEL = atof(argv[2]);
    double h = atof(argv[3]);
    double D = 2.0 * M + DEL;
    CHI = (M + DEL) / D; aco = CHI - 0.5;
    Aco = M * (M + DEL) / D; Bco = M * (M + 1 + DEL) / D; Cco = (M - 1) * (M + DEL) / D;
    Sco = sqrt(Bco * Cco);
    double pc = aco / (Aco + Sco);
    printf("# m=%d delta=%g h=%g p_c=%.15f\n# L p_L zeta zeta*exp(L/2)\n", M, DEL, h, pc);
    for (int a = 4; a < argc; a++) {
        double L = atof(argv[a]);
        double lo = pc, hi = pc + 0.5 * (aco / Aco - pc);
        while (width(hi) > L) hi = pc + 2.0 * (hi - pc);
        for (int it = 0; it < 200 && hi - lo > 1e-17; it++) {
            double mid = 0.5 * (lo + hi);
            if (width(mid) > L) lo = mid; else hi = mid;
        }
        P = 0.5 * (lo + hi);
        double xmax = L + 80.0;
        double llo = -L - 60.0, lhi = 0.0, z = 0;  /* bisection on log J0 */
        for (int it = 0; it < 200; it++) {
            double mid = 0.5 * (llo + lhi);
            int r = shoot(exp(mid), h, xmax, &z);
            if (r > 0) lhi = mid; else llo = mid;
            if (lhi - llo < 1e-15) break;
        }
        double zl, zh;
        shoot(exp(llo), h, xmax, &zl);
        shoot(exp(lhi), h, xmax, &zh);
        double zeta = 0.5 * (zl + zh);
        printf("%g %.15f %.10e %.8f  (J0=%.6e, bracket zeta %.3e..%.3e)\n", L, P, zeta, zeta * exp(L / 2),
               exp(0.5 * (llo + lhi)), zl, zh);
        fflush(stdout);
    }
    return 0;
}
