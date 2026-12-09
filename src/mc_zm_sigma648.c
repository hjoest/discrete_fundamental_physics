/*
 * mc_zm_sigma648.c
 * High-speed, zero-shortcut 4D lattice Monte Carlo engine for Priority #1 audit:
 *   - mode "su3": Exact 4D continuous SU(3) Wilson gauge theory (control benchmark)
 *   - mode "m3c": Continuous Connes block M_3(C) subset R[Sigma(216 x 3)] with
 *                 S = -(beta/3) sum Re Tr(X_plaq) + sum [lambda Tr((X^dag X - I)^2) + gamma |det X - 1|^2]
 *   - mode "zm" : EXACT DISCRETE SIGNED-INTEGER GROUP RING Z_M[Sigma(216 x 3)]!
 *                 Stores 648 actual signed integers c[link][648] in {-M,...,+M} per link,
 *                 weighted by Axiom 2.2(1)'s Plancherel Gaussian W_sigma(c) = exp(-sum c_g^2 / (2 sigma^2)),
 *                 with O(1) exact integer moves c_g -> c_g +- 1, periodic exact drift verification,
 *                 and live cross-block tracking of pi_H(c) in H and pi_C(c) in C.
 *
 * Measures: <P>, <r^2>, <P>/<r^2>^2, <Re det(U_plaq)>, raw Creutz ratios chi(2,2) & chi(3,3),
 *           zero-momentum time-slice connected correlators C_rad(t) and C_B(t) for radial and U(1)_B masses,
 *           and (in zm mode) cross-block correlation between M_3(C), H, and C.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include "sigma648_tables.h"

/* xoshiro256** PRNG */
static uint64_t rng_s[4];
static inline uint64_t rotl(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t rng_u64(void) {
    const uint64_t result = rotl(rng_s[1] * 5, 7) * 9;
    const uint64_t t = rng_s[1] << 17;
    rng_s[2] ^= rng_s[0]; rng_s[3] ^= rng_s[1]; rng_s[1] ^= rng_s[2]; rng_s[0] ^= rng_s[3];
    rng_s[2] ^= t; rng_s[3] = rotl(rng_s[3], 45);
    return result;
}
static void rng_seed(uint64_t seed) {
    for (int i = 0; i < 4; i++) {
        seed += 0x9e3779b97f4a7c15ULL;
        uint64_t z = seed;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        rng_s[i] = z ^ (z >> 31);
    }
}
static inline double rng_dbl(void) { return (rng_u64() >> 11) * (1.0 / 9007199254740992.0); }
static double rng_gauss(void) {
    double u1 = rng_dbl(); if (u1 < 1e-15) u1 = 1e-15;
    double u2 = rng_dbl();
    return sqrt(-2.0 * log(u1)) * cos(6.2831853071795864769 * u2);
}

/* 3x3 complex matrix stored as 18 doubles: [2*(3*r+c)] = re, [2*(3*r+c)+1] = im */
typedef struct { double e[18]; } Mat3;

static inline void m3_zero(Mat3 *A) { memset(A->e, 0, sizeof(A->e)); }
static inline void m3_id(Mat3 *A) {
    m3_zero(A);
    A->e[0] = 1.0; A->e[8] = 1.0; A->e[16] = 1.0;
}
static inline void m3_mul(const Mat3 *A, const Mat3 *B, Mat3 *C) {
    Mat3 R;
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            double re = 0.0, im = 0.0;
            for (int k = 0; k < 3; k++) {
                double ar = A->e[2*(3*i+k)], ai = A->e[2*(3*i+k)+1];
                double br = B->e[2*(3*k+j)], bi = B->e[2*(3*k+j)+1];
                re += ar*br - ai*bi;
                im += ar*bi + ai*br;
            }
            R.e[2*(3*i+j)] = re;
            R.e[2*(3*i+j)+1] = im;
        }
    }
    *C = R;
}
static inline void m3_dag(const Mat3 *A, Mat3 *B) {
    Mat3 R;
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) {
            R.e[2*(3*i+j)]   =  A->e[2*(3*j+i)];
            R.e[2*(3*i+j)+1] = -A->e[2*(3*j+i)+1];
        }
    *B = R;
}
static inline void m3_add_inplace(Mat3 *A, const Mat3 *B) {
    for (int i = 0; i < 18; i++) A->e[i] += B->e[i];
}
static inline double m3_retr(const Mat3 *A) {
    return A->e[0] + A->e[8] + A->e[16];
}
/* Re Tr(A * B) = sum_{i,k} Re(A_{ik} B_{ki}) */
static inline double m3_retr_mul(const Mat3 *A, const Mat3 *B) {
    double s = 0.0;
    for (int i = 0; i < 3; i++)
        for (int k = 0; k < 3; k++) {
            double ar = A->e[2*(3*i+k)], ai = A->e[2*(3*i+k)+1];
            double br = B->e[2*(3*k+i)], bi = B->e[2*(3*k+i)+1];
            s += ar*br - ai*bi;
        }
    return s;
}
static inline void m3_det(const Mat3 *A, double *dre, double *dim) {
    /* Complex 3x3 determinant */
    #define AR(r,c) (A->e[2*(3*(r)+(c))])
    #define AI(r,c) (A->e[2*(3*(r)+(c))+1])
    double c00r = AR(1,1)*AR(2,2) - AI(1,1)*AI(2,2) - (AR(1,2)*AR(2,1) - AI(1,2)*AI(2,1));
    double c00i = AR(1,1)*AI(2,2) + AI(1,1)*AR(2,2) - (AR(1,2)*AI(2,1) + AI(1,2)*AR(2,1));
    double c01r = AR(1,0)*AR(2,2) - AI(1,0)*AI(2,2) - (AR(1,2)*AR(2,0) - AI(1,2)*AI(2,0));
    double c01i = AR(1,0)*AI(2,2) + AI(1,0)*AR(2,2) - (AR(1,2)*AI(2,0) + AI(1,2)*AR(2,0));
    double c02r = AR(1,0)*AR(2,1) - AI(1,0)*AI(2,1) - (AR(1,1)*AR(2,0) - AI(1,1)*AI(2,0));
    double c02i = AR(1,0)*AI(2,1) + AI(1,0)*AR(2,1) - (AR(1,1)*AI(2,0) + AI(1,1)*AR(2,0));
    *dre = (AR(0,0)*c00r - AI(0,0)*c00i) - (AR(0,1)*c01r - AI(0,1)*c01i) + (AR(0,2)*c02r - AI(0,2)*c02i);
    *dim = (AR(0,0)*c00i + AI(0,0)*c00r) - (AR(0,1)*c01i + AI(0,1)*c01r) + (AR(0,2)*c02i + AI(0,2)*c02r);
    #undef AR
    #undef AI
}
static inline double m3_frob2(const Mat3 *A) {
    double s = 0.0;
    for (int i = 0; i < 18; i++) s += A->e[i]*A->e[i];
    return s;
}
/* V_rad(X) = lambda * Tr((X^dag X - I)^2) + gamma * |det X - 1|^2 */
static inline double eval_vrad(const Mat3 *X, double lam, double gam, double *out_tr_dev, double *out_det_dev) {
    double v = 0.0;
    double trd = 0.0, detd = 0.0;
    if (lam > 0.0 || out_tr_dev) {
        Mat3 Xd, H;
        m3_dag(X, &Xd);
        m3_mul(&Xd, X, &H);
        H.e[0] -= 1.0; H.e[8] -= 1.0; H.e[16] -= 1.0;
        trd = m3_frob2(&H);
        v += lam * trd;
    }
    if (gam > 0.0 || out_det_dev) {
        double dr, di;
        m3_det(X, &dr, &di);
        detd = (dr - 1.0)*(dr - 1.0) + di*di;
        v += gam * detd;
    }
    if (out_tr_dev) *out_tr_dev = trd;
    if (out_det_dev) *out_det_dev = detd;
    return v;
}

/* Re-unitarize a 3x3 matrix to exact SU(3) (Gram-Schmidt + phase) */
static void m3_proj_su3(Mat3 *A) {
    double r0[6], r1[6], r2[6];
    for (int j = 0; j < 6; j++) { r0[j] = A->e[j]; r1[j] = A->e[6+j]; }
    /* Normalize row 0 */
    double n0 = 0.0; for (int j = 0; j < 6; j++) n0 += r0[j]*r0[j];
    n0 = 1.0 / sqrt(n0);
    for (int j = 0; j < 6; j++) r0[j] *= n0;
    /* Orthogonalize row 1 against row 0: r1 -= <r0, r1> r0 */
    double dr = 0.0, di = 0.0;
    for (int c = 0; c < 3; c++) {
        dr += r0[2*c]*r1[2*c] + r0[2*c+1]*r1[2*c+1];
        di += r0[2*c]*r1[2*c+1] - r0[2*c+1]*r1[2*c];
    }
    for (int c = 0; c < 3; c++) {
        r1[2*c]   -= (dr*r0[2*c] - di*r0[2*c+1]);
        r1[2*c+1] -= (dr*r0[2*c+1] + di*r0[2*c]);
    }
    double n1 = 0.0; for (int j = 0; j < 6; j++) n1 += r1[j]*r1[j];
    n1 = 1.0 / sqrt(n1);
    for (int j = 0; j < 6; j++) r1[j] *= n1;
    /* Row 2 = (r0 x r1)^* so det = +1 automatically! */
    for (int c = 0; c < 3; c++) {
        int a = (c + 1) % 3, b = (c + 2) % 3;
        double xr = (r0[2*a]*r1[2*b] - r0[2*a+1]*r1[2*b+1]) - (r0[2*b]*r1[2*a] - r0[2*b+1]*r1[2*a+1]);
        double xi = (r0[2*a]*r1[2*b+1] + r0[2*a+1]*r1[2*b]) - (r0[2*b]*r1[2*a+1] + r0[2*b+1]*r1[2*a]);
        r2[2*c] = xr; r2[2*c+1] = -xi;
    }
    for (int j = 0; j < 6; j++) { A->e[j] = r0[j]; A->e[6+j] = r1[j]; A->e[12+j] = r2[j]; }
}

/* Random SU(3) step near identity of amplitude eps */
static void m3_rand_su3_step(Mat3 *R, double eps) {
    /* Multiply 3 random SU(2) subgroup steps */
    m3_id(R);
    int pairs[3][2] = {{0,1},{0,2},{1,2}};
    for (int p = 0; p < 3; p++) {
        double a1 = eps * rng_gauss(), a2 = eps * rng_gauss(), a3 = eps * rng_gauss();
        double norm = sqrt(a1*a1 + a2*a2 + a3*a3);
        double c = cos(norm), s = (norm > 1e-12) ? sin(norm)/norm : 1.0;
        double q0 = c, q1 = s*a1, q2 = s*a2, q3 = s*a3;
        Mat3 S; m3_id(&S);
        int i = pairs[p][0], j = pairs[p][1];
        S.e[2*(3*i+i)] = q0;  S.e[2*(3*i+i)+1] =  q3;
        S.e[2*(3*i+j)] = q2;  S.e[2*(3*i+j)+1] =  q1;
        S.e[2*(3*j+i)] = -q2; S.e[2*(3*j+i)+1] =  q1;
        S.e[2*(3*j+j)] = q0;  S.e[2*(3*j+j)+1] = -q3;
        m3_mul(&S, R, R);
    }
}

/* Lattice indexing */
static int L_LAT = 6;
static int VOL = 0;
static Mat3 *U = NULL; /* 4 * VOL links */
static int8_t *C_INT = NULL; /* 4 * VOL * 648 integers for zm mode */

static inline int site_idx(int x0, int x1, int x2, int x3) {
    x0 = (x0 + L_LAT) % L_LAT;
    x1 = (x1 + L_LAT) % L_LAT;
    x2 = (x2 + L_LAT) % L_LAT;
    x3 = (x3 + L_LAT) % L_LAT;
    return ((x0 * L_LAT + x1) * L_LAT + x2) * L_LAT + x3;
}
static inline int shift_site(int s, int dir, int step) {
    int x[4];
    int t = s;
    x[3] = t % L_LAT; t /= L_LAT;
    x[2] = t % L_LAT; t /= L_LAT;
    x[1] = t % L_LAT; t /= L_LAT;
    x[0] = t;
    x[dir] = (x[dir] + step + L_LAT) % L_LAT;
    return ((x[0] * L_LAT + x[1]) * L_LAT + x[2]) * L_LAT + x[3];
}
static inline int link_idx(int s, int mu) { return 4 * s + mu; }

/* Compute sum of 6 staples around link (s, mu) so that Re Tr(U_{s,mu} * Staple) = sum of 6 plaquettes */
static void compute_staple(int s, int mu, Mat3 *st) {
    m3_zero(st);
    int sp = shift_site(s, mu, +1);
    for (int nu = 0; nu < 4; nu++) {
        if (nu == mu) continue;
        Mat3 t1, t2, d1, d2;
        /* Forward staple: U(s+mu, nu) * U^dag(s+nu, mu) * U^dag(s, nu) */
        int snu = shift_site(s, nu, +1);
        m3_dag(&U[link_idx(snu, mu)], &d1);
        m3_dag(&U[link_idx(s, nu)], &d2);
        m3_mul(&U[link_idx(sp, nu)], &d1, &t1);
        m3_mul(&t1, &d2, &t2);
        m3_add_inplace(st, &t2);
        /* Backward staple: U^dag(s+mu-nu, nu) * U^dag(s-nu, mu) * U(s-nu, nu) */
        int smnu = shift_site(s, nu, -1);
        int spmnu = shift_site(sp, nu, -1);
        m3_dag(&U[link_idx(spmnu, nu)], &d1);
        m3_dag(&U[link_idx(smnu, mu)], &d2);
        m3_mul(&d1, &d2, &t1);
        m3_mul(&t1, &U[link_idx(smnu, nu)], &t2);
        m3_add_inplace(st, &t2);
    }
}

/* Recompute X_e from exact integer array C_INT for link idx */
static double recompute_zm_link(int lidx, double inv_scale, Mat3 *out_X) {
    Mat3 X; m3_zero(&X);
    const int8_t *c = &C_INT[(size_t)lidx * 648];
    for (int g = 0; g < 648; g++) {
        int cg = c[g];
        if (cg == 0) continue;
        double f = cg * inv_scale;
        for (int k = 0; k < 18; k++) X.e[k] += f * SIGMA_M3[g][k];
    }
    double drift = 0.0;
    for (int k = 0; k < 18; k++) {
        double d = fabs(X.e[k] - U[lidx].e[k]);
        if (d > drift) drift = d;
    }
    if (out_X) *out_X = X;
    return drift;
}

/* Compute rectangular Wilson loop W(R, T) averaged over all sites and 6 planes */
static double measure_wilson_loop(int R, int T) {
    double sum = 0.0;
    int count = 0;
    for (int s = 0; s < VOL; s++) {
        for (int mu = 0; mu < 4; mu++) {
            for (int nu = mu + 1; nu < 4; nu++) {
                Mat3 W; m3_id(&W);
                int cur = s;
                for (int r = 0; r < R; r++) {
                    m3_mul(&W, &U[link_idx(cur, mu)], &W);
                    cur = shift_site(cur, mu, +1);
                }
                for (int t = 0; t < T; t++) {
                    m3_mul(&W, &U[link_idx(cur, nu)], &W);
                    cur = shift_site(cur, nu, +1);
                }
                for (int r = 0; r < R; r++) {
                    cur = shift_site(cur, mu, -1);
                    Mat3 d; m3_dag(&U[link_idx(cur, mu)], &d);
                    m3_mul(&W, &d, &W);
                }
                for (int t = 0; t < T; t++) {
                    cur = shift_site(cur, nu, -1);
                    Mat3 d; m3_dag(&U[link_idx(cur, nu)], &d);
                    m3_mul(&W, &d, &W);
                }
                sum += m3_retr(&W) / 3.0;
                count++;
            }
        }
    }
    return sum / count;
}

/* Measure <Re det(U_plaq) / |det(U_plaq)|> (U(1)_B plaquette) */
static double measure_u1b_plaq(void) {
    double sum = 0.0;
    int count = 0;
    for (int s = 0; s < VOL; s++) {
        for (int mu = 0; mu < 4; mu++) {
            for (int nu = mu + 1; nu < 4; nu++) {
                /* det(X1 X2 X3^dag X4^dag) = det(X1) det(X2) det(X3)^* det(X4)^* */
                double r1, i1, r2, i2, r3, i3, r4, i4;
                m3_det(&U[link_idx(s, mu)], &r1, &i1);
                m3_det(&U[link_idx(shift_site(s, mu, +1), nu)], &r2, &i2);
                m3_det(&U[link_idx(shift_site(s, nu, +1), mu)], &r3, &i3);
                m3_det(&U[link_idx(s, nu)], &r4, &i4);
                /* normalize each to unit phase */
                double a1 = atan2(i1, r1), a2 = atan2(i2, r2), a3 = atan2(i3, r3), a4 = atan2(i4, r4);
                sum += cos(a1 + a2 - a3 - a4);
                count++;
            }
        }
    }
    return sum / count;
}

int main(int argc, char **argv) {
    if (argc < 11) {
        fprintf(stderr, "Usage: %s mode(su3|m3c|zm) L beta lam gam sigma M start(hot|cold) n_therm n_meas [seed]\n", argv[0]);
        return 1;
    }
    const char *mode = argv[1];
    L_LAT = atoi(argv[2]);
    double beta = atof(argv[3]);
    double lam = atof(argv[4]);
    double gam = atof(argv[5]);
    double sigma = atof(argv[6]);
    int M_cut = atoi(argv[7]);
    const char *start = argv[8];
    int n_therm = atoi(argv[9]);
    int n_meas = atoi(argv[10]);
    uint64_t seed = (argc > 11) ? (uint64_t)atoll(argv[11]) : 42ULL;

    rng_seed(seed);
    VOL = L_LAT * L_LAT * L_LAT * L_LAT;
    int NLINKS = 4 * VOL;
    U = (Mat3 *)calloc(NLINKS, sizeof(Mat3));

    int is_su3 = (strcmp(mode, "su3") == 0);
    int is_m3c = (strcmp(mode, "m3c") == 0);
    int is_zm  = (strcmp(mode, "zm")  == 0);

    double inv_scale = 1.0 / (sigma * sqrt(648.0));
    double inv_2sig2 = 1.0 / (2.0 * sigma * sigma);

    if (is_zm) {
        C_INT = (int8_t *)calloc((size_t)NLINKS * 648, sizeof(int8_t));
        for (int l = 0; l < NLINKS; l++) {
            int8_t *c = &C_INT[(size_t)l * 648];
            if (strcmp(start, "cold") == 0) {
                /* Cold start near exact identity X = 1.00051 I_3 inside Z_M[Sigma] (for sigma=2, M>=10):
                   c[0] = 10 and c[g] = 3 on the 24 minimal-angle elements S_min (Re Tr = 1.705737). */
                for (int g = 0; g < 648; g++) {
                    double retr = SIGMA_M3[g][0] + SIGMA_M3[g][8] + SIGMA_M3[g][16];
                    int val = (g == 0) ? 10 : ((retr > 1.5 && retr < 2.9) ? 3 : 0);
                    if (val > M_cut) val = M_cut;
                    c[g] = (int8_t)val;
                }
            } else {
                /* Hot start: independent discrete Gaussian in {-M..+M} */
                for (int g = 0; g < 648; g++) {
                    int val = (int)llround(sigma * rng_gauss());
                    if (val > M_cut) val = M_cut;
                    if (val < -M_cut) val = -M_cut;
                    c[g] = (int8_t)val;
                }
            }
            recompute_zm_link(l, inv_scale, &U[l]);
        }
    } else {
        for (int l = 0; l < NLINKS; l++) {
            if (strcmp(start, "cold") == 0) {
                m3_id(&U[l]);
            } else {
                m3_rand_su3_step(&U[l], 2.5);
                if (is_m3c) {
                    for (int k = 0; k < 18; k++) U[l].e[k] += 0.2 * rng_gauss();
                }
            }
        }
    }

    double step_eps = is_su3 ? 0.25 : (0.12 / sqrt(1.0 + 0.05*(lam + gam + beta)));
    double ang_eps  = 0.25;
    int n_hits = is_zm ? 64 : 6;
    double acc_sum = 0.0, prop_sum = 0.0;
    double max_drift = 0.0;

    /* For zm mode: build exact left-multiplication permutation table for the 24 smallest-angle elements S_min of Sigma(216x3)
       so c -> h * c is an O(648) exact bijection preserving W_sigma(c) and V_rad(X) identically! */
    int smin_ids[32];
    int n_smin = 0;
    int smin_perm[32][648];
    if (is_zm) {
        /* Find elements with Re Tr(g) > 1.5 and g != 0 (the 24 minimal-angle elements in S_min, ReTr=1.705737) */
        for (int g = 0; g < 648; g++) {
            double retr = SIGMA_M3[g][0] + SIGMA_M3[g][8] + SIGMA_M3[g][16];
            if (retr > 1.5 && retr < 2.9 && n_smin < 32) {
                smin_ids[n_smin++] = g;
            }
        }
        /* Build permutation smin_perm[k][g] = index of (h_k * g) in SIGMA_M3 */
        for (int k = 0; k < n_smin; k++) {
            Mat3 H; memcpy(H.e, SIGMA_M3[smin_ids[k]], sizeof(H.e));
            for (int g = 0; g < 648; g++) {
                Mat3 G, P; memcpy(G.e, SIGMA_M3[g], sizeof(G.e));
                m3_mul(&H, &G, &P);
                int match = -1;
                for (int j = 0; j < 648; j++) {
                    double d = 0.0;
                    for (int m = 0; m < 18; m++) d += fabs(P.e[m] - SIGMA_M3[j][m]);
                    if (d < 1e-4) { match = j; break; }
                }
                smin_perm[k][g] = match;
            }
        }
    }

    /* Observables accumulators */
    double sum_P = 0.0, sum_r2 = 0.0, sum_trdev = 0.0, sum_detdev = 0.0, sum_u1b = 0.0;
    double sum_W11 = 0.0, sum_W12 = 0.0, sum_W22 = 0.0, sum_W23 = 0.0, sum_W33 = 0.0;
    int max_dt = L_LAT / 2 + 1;
    double *O_rad_mean = (double *)calloc(n_meas * L_LAT, sizeof(double));
    double *O_B_mean   = (double *)calloc(n_meas * L_LAT, sizeof(double));

    /* Cross-block correlation accumulators for zm mode */
    double cb_n = 0, cb_x = 0, cb_h = 0, cb_c = 0, cb_xx = 0, cb_hh = 0, cb_cc = 0, cb_xh = 0, cb_xc = 0;

    int total_sweeps = n_therm + n_meas;
    for (int sw = 0; sw < total_sweeps; sw++) {
        double sw_acc = 0.0, sw_prop = 0.0;
        for (int s = 0; s < VOL; s++) {
            for (int mu = 0; mu < 4; mu++) {
                int lidx = link_idx(s, mu);
                Mat3 st;
                compute_staple(s, mu, &st);

                if (is_su3) {
                    Mat3 cur = U[lidx];
                    double old_act = -(beta / 3.0) * m3_retr_mul(&cur, &st);
                    for (int h = 0; h < n_hits; h++) {
                        Mat3 R, prop;
                        m3_rand_su3_step(&R, step_eps);
                        m3_mul(&R, &cur, &prop);
                        double new_act = -(beta / 3.0) * m3_retr_mul(&prop, &st);
                        double dS = new_act - old_act;
                        sw_prop += 1.0;
                        if (dS <= 0.0 || rng_dbl() < exp(-dS)) {
                            cur = prop; old_act = new_act; sw_acc += 1.0;
                        }
                    }
                    if ((sw & 7) == 0) m3_proj_su3(&cur);
                    U[lidx] = cur;
                } else if (is_m3c) {
                    Mat3 cur = U[lidx];
                    double cur_vrad = eval_vrad(&cur, lam, gam, NULL, NULL);
                    double old_act = -(beta / 3.0) * m3_retr_mul(&cur, &st) + cur_vrad;
                    /* 1. Exact SU(3) angular refresh (leaves V_rad identically invariant!) */
                    for (int h = 0; h < 4; h++) {
                        Mat3 R, prop;
                        m3_rand_su3_step(&R, ang_eps);
                        m3_mul(&R, &cur, &prop);
                        double new_act = -(beta / 3.0) * m3_retr_mul(&prop, &st) + cur_vrad;
                        double dS = new_act - old_act;
                        if (dS <= 0.0 || rng_dbl() < exp(-dS)) {
                            cur = prop; old_act = new_act;
                        }
                    }
                    /* 2. Full 18-component Cartesian M_3(C) update (radial + U(1)_B + angular) */
                    for (int h = 0; h < n_hits; h++) {
                        Mat3 prop = cur;
                        for (int k = 0; k < 18; k++) prop.e[k] += step_eps * rng_gauss();
                        double new_act = -(beta / 3.0) * m3_retr_mul(&prop, &st) + eval_vrad(&prop, lam, gam, NULL, NULL);
                        double dS = new_act - old_act;
                        sw_prop += 1.0;
                        if (dS <= 0.0 || rng_dbl() < exp(-dS)) {
                            cur = prop; old_act = new_act; sw_acc += 1.0;
                        }
                    }
                    U[lidx] = cur;
                } else if (is_zm) {
                    Mat3 cur = U[lidx];
                    int8_t *c = &C_INT[(size_t)lidx * 648];
                    double cur_vrad = eval_vrad(&cur, lam, gam, NULL, NULL);
                    double old_act = -(beta / 3.0) * m3_retr_mul(&cur, &st) + cur_vrad;
                    /* 1. Exact Sigma(216x3) permutation move c -> h * c (h in S_min; S_min = S_min^-1 symmetric!)
                          Preserves W_sigma(c) and V_rad(X) identically! */
                    if (n_smin > 0 && beta < 12.0) {
                        int hk = (int)(rng_u64() % (uint64_t)n_smin);
                        Mat3 H, prop;
                        memcpy(H.e, SIGMA_M3[smin_ids[hk]], sizeof(H.e));
                        m3_mul(&H, &cur, &prop);
                        double new_act = -(beta / 3.0) * m3_retr_mul(&prop, &st) + cur_vrad;
                        double dS = new_act - old_act;
                        if (dS <= 0.0 || rng_dbl() < exp(-dS)) {
                            int8_t tmp[648];
                            for (int g = 0; g < 648; g++) tmp[smin_perm[hk][g]] = c[g];
                            memcpy(c, tmp, 648);
                            cur = prop;
                            old_act = new_act;
                        }
                    }
                    /* 2. Exact single-slot discrete integer moves c_g -> c_g +- 1 */
                    for (int h = 0; h < n_hits; h++) {
                        int g = (int)(rng_u64() % 648ULL);
                        int dir = (rng_u64() & 1ULL) ? +1 : -1;
                        int old_c = c[g];
                        int new_c = old_c + dir;
                        sw_prop += 1.0;
                        if (new_c > M_cut || new_c < -M_cut) continue;
                        double dS_gauss = (double)(new_c*new_c - old_c*old_c) * inv_2sig2;
                        Mat3 prop = cur;
                        double df = dir * inv_scale;
                        for (int k = 0; k < 18; k++) prop.e[k] += df * SIGMA_M3[g][k];
                        double new_act = -(beta / 3.0) * m3_retr_mul(&prop, &st) + eval_vrad(&prop, lam, gam, NULL, NULL);
                        double dS = (new_act - old_act) + dS_gauss;
                        if (dS <= 0.0 || rng_dbl() < exp(-dS)) {
                            c[g] = (int8_t)new_c;
                            cur = prop;
                            old_act = new_act;
                            sw_acc += 1.0;
                        }
                    }
                    U[lidx] = cur;
                }
            }
        }

        /* Adaptive step size during first half of thermalization for su3 / m3c */
        if (!is_zm && sw < n_therm / 2) {
            double acc_rate = sw_acc / sw_prop;
            if (acc_rate < 0.40) step_eps *= 0.90;
            else if (acc_rate > 0.60) step_eps *= 1.10;
        }

        /* Periodic drift check in zm mode */
        if (is_zm && (sw % 50 == 49)) {
            for (int l = 0; l < NLINKS; l++) {
                Mat3 exactX;
                double dr = recompute_zm_link(l, inv_scale, &exactX);
                if (dr > max_drift) max_drift = dr;
                U[l] = exactX;
            }
        }

        if (sw >= n_therm) {
            int mi = sw - n_therm;
            acc_sum += sw_acc; prop_sum += sw_prop;

            double W11 = measure_wilson_loop(1, 1);
            sum_W11 += W11;
            sum_P += W11;
            /* Measure larger Wilson loops every sweep for clean Creutz ratios */
            sum_W12 += measure_wilson_loop(1, 2);
            sum_W22 += measure_wilson_loop(2, 2);
            if (L_LAT >= 6) {
                sum_W23 += measure_wilson_loop(2, 3);
                sum_W33 += measure_wilson_loop(3, 3);
            }
            sum_u1b += measure_u1b_plaq();

            /* Radial & U(1)_B time-slice operators */
            double r2_acc = 0.0, trd_acc = 0.0, detd_acc = 0.0;
            for (int t = 0; t < L_LAT; t++) {
                double orad = 0.0, ob = 0.0;
                for (int x1 = 0; x1 < L_LAT; x1++)
                for (int x2 = 0; x2 < L_LAT; x2++)
                for (int x3 = 0; x3 < L_LAT; x3++) {
                    int s = site_idx(t, x1, x2, x3);
                    for (int mu = 0; mu < 4; mu++) {
                        int lidx = link_idx(s, mu);
                        double r2 = m3_frob2(&U[lidx]) / 3.0;
                        double trd, detd;
                        eval_vrad(&U[lidx], 1.0, 1.0, &trd, &detd);
                        r2_acc += r2; trd_acc += trd; detd_acc += detd;
                        if (mu > 0) { /* spatial links on time slice t */
                            orad += r2;
                            double dr, di;
                            m3_det(&U[lidx], &dr, &di);
                            ob += di;
                        }
                    }
                }
                O_rad_mean[mi * L_LAT + t] = orad;
                O_B_mean[mi * L_LAT + t]   = ob;
            }
            sum_r2 += r2_acc / NLINKS;
            sum_trdev += trd_acc / NLINKS;
            sum_detdev += detd_acc / NLINKS;

            /* Cross-block tracking on a subset of links in zm mode */
            if (is_zm && (mi % 5 == 0)) {
                for (int l = 0; l < NLINKS; l += 16) {
                    const int8_t *c = &C_INT[(size_t)l * 648];
                    double r2x = m3_frob2(&U[l]) / 3.0;
                    double q[4] = {0,0,0,0}, z[2] = {0,0};
                    for (int g = 0; g < 648; g++) {
                        int cg = c[g];
                        if (!cg) continue;
                        for (int k = 0; k < 4; k++) q[k] += cg * SIGMA_H[g][k];
                        z[0] += cg * SIGMA_C[g][0];
                        z[1] += cg * SIGMA_C[g][1];
                    }
                    double r2h = (q[0]*q[0]+q[1]*q[1]+q[2]*q[2]+q[3]*q[3]) / (sigma*sigma*648.0);
                    double r2c = (z[0]*z[0]+z[1]*z[1]) / (sigma*sigma*648.0);
                    cb_n += 1.0; cb_x += r2x; cb_h += r2h; cb_c += r2c;
                    cb_xx += r2x*r2x; cb_hh += r2h*r2h; cb_cc += r2c*r2c;
                    cb_xh += r2x*r2h; cb_xc += r2x*r2c;
                }
            }
        }
    }

    double P = sum_P / n_meas;
    double r2 = sum_r2 / n_meas;
    double P_norm = P / (r2 * r2);
    double W11 = sum_W11 / n_meas, W12 = sum_W12 / n_meas, W22 = sum_W22 / n_meas;
    double chi22 = (W11 > 0 && W22 > 0 && W12 > 0) ? -log((W22 * W11) / (W12 * W12)) : NAN;
    double W23 = sum_W23 / n_meas, W33 = sum_W33 / n_meas;
    double chi33 = (L_LAT >= 6 && W22 > 0 && W33 > 0 && W23 > 0) ? -log((W33 * W22) / (W23 * W23)) : NAN;

    /* Compute connected zero-momentum time-slice correlators C_rad(dt) and C_B(dt) */
    double mean_orad = 0.0, mean_ob = 0.0;
    for (int i = 0; i < n_meas * L_LAT; i++) { mean_orad += O_rad_mean[i]; mean_ob += O_B_mean[i]; }
    mean_orad /= (n_meas * L_LAT);
    mean_ob   /= (n_meas * L_LAT);

    double Crad[8] = {0}, CB[8] = {0};
    for (int dt = 0; dt < max_dt && dt < 8; dt++) {
        double sr = 0.0, sb = 0.0;
        for (int mi = 0; mi < n_meas; mi++) {
            for (int t = 0; t < L_LAT; t++) {
                int t2 = (t + dt) % L_LAT;
                sr += (O_rad_mean[mi*L_LAT + t] - mean_orad) * (O_rad_mean[mi*L_LAT + t2] - mean_orad);
                sb += (O_B_mean[mi*L_LAT + t]   - mean_ob)   * (O_B_mean[mi*L_LAT + t2]   - mean_ob);
            }
        }
        Crad[dt] = sr / (n_meas * L_LAT);
        CB[dt]   = sb / (n_meas * L_LAT);
    }
    double m_rad = (Crad[0] > 0 && Crad[1] > 0) ? log(Crad[0] / Crad[1]) : NAN;
    double m_B   = (CB[0]   > 0 && CB[1]   > 0) ? log(CB[0]   / CB[1])   : NAN;

    printf("MODE=%-3s L=%d beta=%5.2f lam=%5.1f gam=%5.1f start=%-4s | acc=%.3f | <P>=%.5f <r2>=%.5f P/r4=%.5f | u1b_P=%.5f | chi22=%+.4f chi33=%+.4f | C_rad(1/0)=%+.4f (m_rad=%.2f) C_B(1/0)=%+.4f (m_B=%.2f) | trDev=%.4f detDev=%.4f\n",
           mode, L_LAT, beta, lam, gam, start, acc_sum / prop_sum,
           P, r2, P_norm, sum_u1b / n_meas, chi22, chi33,
           (Crad[0] > 0) ? Crad[1]/Crad[0] : NAN, m_rad,
           (CB[0]   > 0) ? CB[1]/CB[0]     : NAN, m_B,
           sum_trdev / n_meas, sum_detdev / n_meas);

    if (is_zm) {
        double mx = cb_x/cb_n, mh = cb_h/cb_n, mc = cb_c/cb_n;
        double vx = cb_xx/cb_n - mx*mx, vh = cb_hh/cb_n - mh*mh, vc = cb_cc/cb_n - mc*mc;
        double corr_xh = (cb_xh/cb_n - mx*mh) / sqrt(vx*vh + 1e-18);
        double corr_xc = (cb_xc/cb_n - mx*mc) / sqrt(vx*vc + 1e-18);
        printf("  [ZM AUDIT] sigma=%.2f M=%d max_float_drift=%.2e | <r2_H>=%.4f (exp 1.00) <r2_C>=%.4f (exp 1.00) | corr(M3,H)=%+.4f corr(M3,C)=%+.4f\n",
               sigma, M_cut, max_drift, mh, mc, corr_xh, corr_xc);
    }

    free(U); free(C_INT); free(O_rad_mean); free(O_B_mean);
    return 0;
}
