/* Bond percolation on preferential attachment with fixed out-degree m and offset delta.
 *
 * model 'd': HvdHR model (d): vertex v >= 3 sends m edges; stub j goes to u < v with
 *            probability (d_u(v,j-1)+delta)/c_{v,j}; no self-loops.  Seed: vertices 1,2
 *            joined by m parallel edges.
 * model 'a': the collapsed model of van der Hofstad's notes: PA^{(1,delta/m)}_{mn}, minis
 *            (j-1)m+1..jm collapsed to vertex j (self-loops allowed; they are irrelevant here).
 * Each edge is retained independently with probability p; components by union-find.
 *
 * Usage: pasim model m delta p log2n_min log2n_max runs seed
 * Output per n: mean and sd of |C1| log n / sqrt n, mean |C1|/sqrt n, mean |C2|/sqrt n.
 * cc -O2 -o pasim pasim.c -lm
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>

static uint64_t s[4];
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static uint64_t next(void)
{   /* xoshiro256** */
    uint64_t r = rotl(s[1] * 5, 7) * 9, t = s[1] << 17;
    s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45);
    return r;
}
static void seedrng(uint64_t x)
{
    for (int i = 0; i < 4; i++) {   /* splitmix64 */
        uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL; z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        s[i] = z ^ (z >> 31);
    }
}
static inline double unif(void) { return (next() >> 11) * 0x1.0p-53; }
static inline uint32_t unifint(uint32_t n) { return (uint32_t)(unif() * n); }  /* 0..n-1 */

static uint32_t *par, *sz;
static uint32_t find(uint32_t x)
{
    while (par[x] != x) { par[x] = par[par[x]]; x = par[x]; }
    return x;
}
static void unite(uint32_t a, uint32_t b)
{
    a = find(a); b = find(b);
    if (a == b) return;
    if (sz[a] < sz[b]) { uint32_t t = a; a = b; b = t; }
    par[b] = a; sz[a] += sz[b];
}

int main(int argc, char **argv)
{
    if (argc < 8) { fprintf(stderr, "usage: %s model m delta p k0 k1 runs seed\n", argv[0]); return 1; }
    char model = argv[1][0];
    int m = atoi(argv[2]); double delta = atof(argv[3]), p = atof(argv[4]);
    int k0 = atoi(argv[5]), k1 = atoi(argv[6]), runs = atoi(argv[7]);
    seedrng(strtoull(argv[8], NULL, 10));
    printf("# model %c m=%d delta=%g p=%.15f runs=%d\n# n  mean(|C1|log n/sqrt n) sd  mean(|C1|/sqrt n)  mean(|C2|/sqrt n)\n",
           model, m, delta, p, runs);
    for (int k = k0; k <= k1; k++) {
        uint32_t n = 1u << k;
        size_t maxends = (size_t)2 * m * n + 8;
        uint32_t *ends = malloc(maxends * sizeof *ends);
        par = malloc((n + 1) * sizeof *par); sz = malloc((n + 1) * sizeof *sz);
        double s1 = 0, s2 = 0, sc1 = 0, sc2 = 0;
        for (int r = 0; r < runs; r++) {
            for (uint32_t i = 0; i <= n; i++) { par[i] = i; sz[i] = 1; }
            size_t ne = 0;
            if (model == 'd') {
                for (int j = 0; j < m; j++) { ends[ne++] = 1; ends[ne++] = 2; if (unif() < p) unite(1, 2); }
                for (uint32_t v = 3; v <= n; v++) {
                    for (int j = 0; j < m; j++) {
                        double W = (double)ne + delta * (v - 1);
                        double u = unif() * W;
                        uint32_t t = (u < ne) ? ends[(size_t)u] : 1 + unifint(v - 1);
                        ends[ne++] = t;
                        if (unif() < p) unite(v, t);
                    }
                    for (int j = 0; j < m; j++) ends[ne++] = v;
                }
            } else {   /* collapsed model (a): minis with offset delta/m */
                double dp = delta / m;
                uint64_t N = (uint64_t)m * n;
                for (uint64_t sm = 1; sm <= N; sm++) {
                    uint32_t vs = (uint32_t)((sm - 1) / m + 1);
                    double old = (double)(sm - 1);
                    double W = old * (2 + dp) + 1 + dp;
                    double u = unif() * W;
                    uint64_t tm;
                    if (u < 2 * old) tm = ends[(size_t)u];
                    else if (u < 2 * old + dp * old) tm = 1 + (uint64_t)(unif() * old);
                    else tm = sm;
                    if (tm > old) tm = sm;  /* guard: self */
                    ends[ne++] = (uint32_t)sm; ends[ne++] = (uint32_t)tm;
                    uint32_t vt = (uint32_t)((tm - 1) / m + 1);
                    if (vt != vs && unif() < p) unite(vs, vt);
                }
            }
            uint32_t c1 = 0, c2 = 0;
            for (uint32_t i = 1; i <= n; i++) if (par[i] == i) {
                if (sz[i] > c1) { c2 = c1; c1 = sz[i]; } else if (sz[i] > c2) c2 = sz[i];
            }
            double x = c1 * log((double)n) / sqrt((double)n);
            s1 += x; s2 += x * x; sc1 += c1 / sqrt((double)n); sc2 += c2 / sqrt((double)n);
        }
        double mu = s1 / runs, sd = sqrt(fmax(0, s2 / runs - mu * mu));
        printf("%u %.4f %.4f %.4f %.4f\n", n, mu, sd, sc1 / runs, sc2 / runs);
        fflush(stdout);
        free(ends); free(par); free(sz);
    }
    return 0;
}
