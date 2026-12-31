/* SPDX-License-Identifier: GPL-3.0-or-later
   Water, mud and sand moved by lock gates: weakly compressible SPH over a bed that erodes and shoals.

   Half the lock is solved (y = 0 is the centreline). x runs along the lock, z is up, still water at 0.
   Water particles carry mud and sand as kg per particle. The bed is a height map with a fresh layer on top of
   the native ground. Everything that leaves the bed enters a particle, and the reverse, so mass balances.
   Usage: lockSph SETTINGS BED_IN OUT_PREFIX   (written and read by lock_sph.py)                              */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>
#ifdef __AVX__
#include <immintrin.h>
#endif
#define G 9.81f
#define RHO 1000.f
#define KAPPA 0.41f
#define EVEN 1.0075f                                                          /* what the kernel sums to over evenly packed grains at this reach */
#define NG 2
#define MAXT 64
typedef float R;

static struct { double dp, xa, xb, half, chalf, xl, floor, top, c0, alpha, cs, delta, cfl, calm, even, spare, end, frame, log, ks, level[3], conc[3][2],
    ws[2], d50, tau_dep, tau_fresh, tau_native, m_fresh, m_native, dens_mud, dens_sand, slab, ramp; int threads; } S;
static int kind[NG], nop[NG], nhold; static double op[NG][MAXT][2], hold[MAXT][3], gx[NG];

static double num(const char *t, const char *k, double d) { char key[64]; snprintf(key, 64, "\n%s ", k); const char *p = strstr(t, key); return p ? atof(p + strlen(key)) : d; }
static int list(const char *t, const char *k, double *v, int n) { char key[64]; snprintf(key, 64, "\n%s ", k); const char *p = strstr(t, key); int c = 0; if (!p) return 0; p += strlen(key);
    while (c < n) { char *e; double q = strtod(p, &e); if (e == p) break; v[c++] = q; p = e; while (*p == ' ') p++; if (*p == '\n') break; } return c; }
static double table(double (*a)[2], int n, double t) { if (n < 1) return 0; if (t <= a[0][0]) return a[0][1]; for (int i = 1; i < n; i++) if (t < a[i][0]) return a[i-1][1] + (a[i][1] - a[i-1][1]) * (t - a[i-1][0]) / (a[i][0] - a[i-1][0]); return a[n-1][1]; }

/* ---- particles ---- */
#define FIELDS 13
enum { X, Y, Z, U, V, W, D, P, M, VOL, NUT, MUD, SAND };
static int n, cap; static R *f[FIELDS], *g_[FIELDS], *room, *mu, *cm, *csa, *ax, *ay, *az, *dd, *full, *s2, *q1, *q2, *hx, *hy, *hz; static int *cell;
static int nb; static R *b[8], *bs[8]; enum { BX, BY, BZ, BU, BV, BW, BVOL, BK };            /* walls: position, speed, volume, on or off */
static int nbx; static R *home[3]; static signed char *part;                                 /* part: 0 wall, 1 floor, 2.. gate, 10 11 pistons */
static R h, cs2, lo[3]; static int nc[3]; static int *start, *bstart; static double cs[3], skin;                                                                 /* cells: short along x, half a reach across */
#define MAXN 232
#define RUNS 25
static int *nf, *nw, (*lf)[2 * RUNS], (*lw)[2 * RUNS], *slot, *pick, picks;                 /* runs of neighbours in sorted order (first, count) for water and walls; grains by a gate have a hand-picked list */
/* ---- bed map ---- */
static int bx, by; static double *zb, *zb0, (*fresh)[2], (*native)[2], *tau, *ub, *vb, *cnt, (*cb)[2]; static char *wetbed; static double shear0; static int *bcell;

static inline int bedat(R x, R y) { int i = (int)((x - S.xa) / S.dp), j = (int)(y / S.dp); i = i < 0 ? 0 : i >= bx ? bx - 1 : i; j = j < 0 ? 0 : j >= by ? by - 1 : j; return i * by + j; }
static int inside(double x, double y) { return y > 0 && y < (fabs(x) < S.xl ? S.chalf : S.half); }

static void bin(int count, R **a, int nf, R **o, int *st) {
    int N = nc[0] * nc[1] * nc[2]; memset(st, 0, (N + 2) * sizeof(int));
    #pragma omp parallel for
    for (int i = 0; i < count; i++) { int c[3]; for (int k = 0; k < 3; k++) { c[k] = (int)((a[k][i] - lo[k]) / cs[k]); c[k] = c[k] < 0 ? 0 : c[k] >= nc[k] ? nc[k] - 1 : c[k]; } cell[i] = (c[1] * nc[2] + c[2]) * nc[0] + c[0]; }
    for (int i = 0; i < count; i++) st[cell[i] + 2]++;
    for (int c = 0; c < N; c++) st[c + 2] += st[c + 1];
    static int *to; static int toc; if (toc < count) { to = realloc(to, count * sizeof(int)); toc = count; }
    for (int i = 0; i < count; i++) to[i] = st[cell[i] + 1]++;
    #pragma omp parallel for
    for (int k = 0; k < nf; k++) for (int i = 0; i < count; i++) o[k][to[i]] = a[k][i];
}

static double wallpos[2], wallv[2], gateo[NG];
/* Put the floor on the bed and the end walls where they have got to, and sort them. */
static void walls(void) {
    double r = S.dp;
    #pragma omp parallel for
    for (int i = 0; i < nbx; i++) { double x = home[0][i], y = home[1][i], z = home[2][i], u = 0; int p = part[i];
        if (p == 1) z += zb[bedat(x, y)]; else if (p >= 10) { x += wallpos[p - 10]; u = wallv[p - 10]; }
        bs[BX][i] = x; bs[BY][i] = y; bs[BZ][i] = z; bs[BU][i] = u; bs[BV][i] = bs[BW][i] = 0; bs[BVOL][i] = r * r * r; bs[BK][i] = p; }
    bin(nbx, bs, 8, b, bstart); nb = nbx;
}
static void push_ends(double dt) { 
    #pragma omp parallel for
    for (int i = 0; i < nb; i++) if (b[BK][i] > 9.5f) { int e = b[BK][i] > 10.5f; b[BX][i] += wallv[e] * dt; b[BU][i] = wallv[e]; } }

/* Gates are sheets with no thickness. A line between two points is blocked if it goes through the leaf. */
static inline int blocked(int g, R x0, R y0, R z0, R x1, R y1, R z1) { double t = (gx[g] - x0) / (x1 - x0); return kind[g] == 0 ? y0 + t * (y1 - y0) > gateo[g] * S.chalf : z0 + t * (z1 - z0) > S.floor + gateo[g] * (S.top - S.floor); }

/* Find the runs of water and wall grains near one place: fluid order is by row (y, z), then along x. */
static inline int runs(const int *st, R x, R y, R z, R rl, int *o) {
    int m = 0, iy = (int)((y - lo[1]) / cs[1]), iz = (int)((z - lo[2]) / cs[2]); iy = iy < 0 ? 0 : iy >= nc[1] ? nc[1] - 1 : iy; iz = iz < 0 ? 0 : iz >= nc[2] ? nc[2] - 1 : iz;
    for (int a = iy > 1 ? iy - 2 : 0; a <= iy + 2 && a < nc[1]; a++) { double dy = a == iy ? 0 : a < iy ? y - (lo[1] + (a + 1) * cs[1]) : lo[1] + a * cs[1] - y; if (a == 0 || a == nc[1] - 1) dy = 0;
        for (int c = iz > 1 ? iz - 2 : 0; c <= iz + 2 && c < nc[2]; c++) { double dz = c == iz ? 0 : c < iz ? z - (lo[2] + (c + 1) * cs[2]) : lo[2] + c * cs[2] - z; if (c == 0 || c == nc[2] - 1) dz = 0; double left = rl * rl - dy * dy - dz * dz; if (left <= 0) continue;
            double w = sqrt(left); int i0 = (int)((x - w - lo[0]) / cs[0]), i1 = (int)((x + w - lo[0]) / cs[0]), row = (a * nc[2] + c) * nc[0]; i0 = i0 < 0 ? 0 : i0 >= nc[0] ? nc[0] - 1 : i0; i1 = i1 < 0 ? 0 : i1 >= nc[0] ? nc[0] - 1 : i1; int s0 = st[row + i0], e = st[row + i1 + 1]; if (e > s0) { o[2 * m] = s0; o[2 * m + 1] = e - s0; m++; } } }
    return m;
}
static inline int other(int a, int b2) { return (int)((f[Y][a] - lo[1]) / cs[1]) != (int)((f[Y][b2] - lo[1]) / cs[1]) || (int)((f[Z][a] - lo[2]) / cs[2]) != (int)((f[Z][b2] - lo[2]) / cs[2]); }     /* in different rows */
/* Water behind a leaf is not felt; the leaf's own grains stand in for it there. */
static int lists(void) {
    const R rl = 2 * h + skin; int over = 0; picks = 0;
    #pragma omp parallel for schedule(dynamic, 512) reduction(+:over)
    for (int i = 0; i < n; i++) { const R xi = f[X][i], yi = f[Y][i], zi = f[Z][i]; nf[i] = runs(start, xi, yi, zi, rl, lf[i]); nw[i] = runs(bstart, xi, yi, zi, rl, lw[i]); slot[i] = -1; const R by_gate = rl + 3 * S.dp; int g = fabsf(xi - (R)gx[0]) < by_gate ? 0 : fabsf(xi - (R)gx[1]) < by_gate ? 1 : -1, spill = 0;
        /* a short row can end beside the start of the next: then the spare places would hold near grains */
        for (int q = 0; q < nf[i]; q++) for (int k = lf[i][2 * q] + lf[i][2 * q + 1], e = lf[i][2 * q] + (lf[i][2 * q + 1] + 7) / 8 * 8; k < e; k++) spill |= fabsf(f[X][k] - xi) < rl && fabsf(f[Y][k] - yi) < rl && fabsf(f[Z][k] - zi) < rl && k < n && other(k, lf[i][2 * q]);
        if (g < 0 && !spill) continue;
        int me; 
        #pragma omp atomic capture
        me = picks++;
        if (me >= cap) { over++; continue; } slot[i] = me; int *A = pick + (size_t)me * 2 * MAXN, *B = A + MAXN, a = 1, d = 1; R side = g < 0 ? 0 : xi - (R)gx[g];
        for (int q = 0; q < nf[i]; q++) for (int j = lf[i][2 * q], e = j + lf[i][2 * q + 1]; j < e; j++) { R rx = xi - f[X][j], ry = yi - f[Y][j], rz = zi - f[Z][j]; if (rx*rx + ry*ry + rz*rz > rl * rl || (g >= 0 && side * (f[X][j] - (R)gx[g]) < 0 && blocked(g, xi, yi, zi, f[X][j], f[Y][j], f[Z][j]))) continue; if (a < MAXN - 9) A[a++] = j; else over++; }
        for (int q = 0; q < nw[i]; q++) for (int j = lw[i][2 * q], e = j + lw[i][2 * q + 1]; j < e; j++) { R rx = xi - b[BX][j], ry = yi - b[BY][j], rz = zi - b[BZ][j]; if (rx*rx + ry*ry + rz*rz > rl * rl || (b[BK][j] > 1.5f && b[BK][j] < 9.5f && !(g >= 0 && side * (b[BX][j] - (R)gx[g]) < 0 && blocked(g, xi, yi, zi, b[BX][j], b[BY][j], b[BZ][j])))) continue; if (d < MAXN - 9) B[d++] = j; else over++; }
        A[0] = a - 1; B[0] = d - 1; }
    return over;
}

/* A grain that slips into solid ground is put back at the nearest face, moving with that face. Counts how often. */
static long caught;
static inline int back(int i, double x0) {
    double x = f[X][i], y = f[Y][i], z = f[Z][i], eps = .15 * S.dp; int hit = 0;
    for (int g = 0; g < NG; g++) { if (fabs(x - gx[g]) > S.dp || !(kind[g] ? z > S.floor + gateo[g] * (S.top - S.floor) : y > gateo[g] * S.chalf)) continue; double side = x0 > gx[g] ? 1 : -1, d = side * (x - gx[g]);
        if (d <= 0) { x = gx[g] + side * eps; f[U][i] = 0; hit = 1; } else if (d < .4 * S.dp) { x += side * .02 * S.dp; if (side * f[U][i] < 0) f[U][i] = 0; } }          /* a leaf sliding past eases grains out of its way instead of kicking them */
    if (y > S.half) { y = S.half - eps; f[V][i] = fmin(f[V][i], 0); hit = 1; }
    if (fabs(x) < S.xl && y > S.chalf) { hit = 1; if (y - S.chalf < S.xl - fabs(x)) { y = S.chalf - eps; f[V][i] = fmin(f[V][i], 0); } else { x = (x > 0 ? 1 : -1) * (S.xl + eps); f[U][i] = 0; } }
    if (x < S.xa + wallpos[0]) { x = S.xa + wallpos[0] + eps; f[U][i] = wallv[0]; hit = 1; } if (x > S.xb + wallpos[1]) { x = S.xb + wallpos[1] - eps; f[U][i] = wallv[1]; hit = 1; }
    if (y < 0) { y = -y; f[V][i] = -f[V][i]; }
    f[X][i] = x; f[Y][i] = y; f[Z][i] = z; return hit;
}

/* Runs are read eight grains at a time. Spare places at the end of a run hold grains too far off to count, so they add nothing. */
typedef R V8 __attribute__((vector_size(32)));
typedef int I8 __attribute__((vector_size(32)));
typedef R U8 __attribute__((vector_size(32), aligned(4), may_alias));
#define AT8(p) (*(const U8 *)(p))
#define PICK(m, a, b) ((V8)(((I8)(m) & (I8)(a)) | (~(I8)(m) & (I8)(b))))
static inline V8 root(V8 a) {
#ifdef __AVX__
    return (V8)_mm256_sqrt_ps((__m256)a);
#else
    for (int k = 0; k < 8; k++) a[k] = sqrtf(a[k]);
    return a;
#endif
}
static inline R total(V8 a) { return ((a[0] + a[1]) + (a[2] + a[3])) + ((a[4] + a[5]) + (a[6] + a[7])); }
typedef R Buf[16][MAXN];
static inline void fetch(const R *from, const int *A, R *to, R spare) { int m = A[0]; for (int k = 0; k < m; k++) to[k] = from[A[k + 1]]; for (int k = m; k < m + 8; k++) to[k] = spare; }
#define NEAR(p) const V8 rx = xi - AT8(p[0] + j), ry = yi - AT8(p[1] + j), rz = zi - AT8(p[2] + j), r2 = rx*rx + ry*ry + rz*rz; const I8 in = r2 < rc2; const V8 t = 1.f - (.5f * hinv) * root(r2), t3 = (V8)((I8)(t * t * t) & in), F = kf * t3
#define EACH(N, L) for (int m = 0; m < N; m++) for (int j = (L)[2 * m], v = ((L)[2 * m + 1] + 7) / 8; v > 0; v--, j += 8)

/* Height of the water surface over each map cell, averaged with its neighbours on the same side of the gates. */
static float *top_, *deep_, *line_, *lean_;                                    /* deep_ is 1 for a grain well inside the water */
static void surface(void) {
    int N = bx * by; static double *a; if (!a) { a = malloc(N * 8); top_ = malloc(N * 4); } memset(a, 0, N * 8);
    for (int i = 0; i < n; i++) if (f[Z][i] < S.top + .5) a[bedat(f[X][i], f[Y][i])] += f[M][i] / fmaxf(f[D][i], RHO);
    #pragma omp parallel for
    for (int c = 0; c < N; c++) { int i0 = c / by, j0 = c % by; double s = 0, x0 = S.xa + (i0 + .5) * S.dp; int m = 0;
        for (int i = i0 - 1; i <= i0 + 1; i++) for (int j = j0 - 1; j <= j0 + 1; j++) { if (i < 0 || i >= bx || j < 0 || j >= by) continue; int d = i * by + j; double x = S.xa + (i + .5) * S.dp; if (!wetbed[d] || (x - gx[0]) * (x0 - gx[0]) < 0 || (x - gx[1]) * (x0 - gx[1]) < 0) continue; s += zb[d] + a[d] / (S.dp * S.dp); m++; }
        top_[c] = m ? s / m : S.floor; }
    /* a still-water level that varies gently along the lock: the lowest level within 3 m, then smoothed, then followed in time */
    static double *raw, *low; static int begun; int w = lround(3 / S.dp); if (!raw) { raw = malloc(bx * 8); low = malloc(bx * 8); line_ = malloc(bx * 4); lean_ = malloc(bx * 4); }
    for (int i = 0; i < bx; i++) { double s = 0; int m = 0; for (int j = 0; j < by; j++) if (wetbed[i * by + j] && top_[i * by + j] > S.floor + 2 * S.dp) { s += top_[i * by + j]; m++; } raw[i] = m ? s / m : 1e9; }
    int one = 0, last = bx - 1; double inner = S.xa + fmax(wallpos[0], 0) + 2 * S.dp, outer = S.xb + fmin(wallpos[1], 0) - 2 * S.dp; while (one < last && S.xa + one * S.dp < inner - 1e-6) one++; while (last > one && S.xa + (last + 1) * S.dp > outer + 1e-6) last--;
    for (int i = 0; i < bx; i++) if (i < one || i > last) raw[i] = raw[i < one ? one : last];                                   /* columns the end walls have swept, or touch, say nothing */
    for (int i = 0; i < bx; i++) { low[i] = 1e9; for (int k = i - w; k <= i + w; k++) if (k >= 0 && k < bx) low[i] = fmin(low[i], raw[k]); if (low[i] > 1e8) low[i] = fmin(S.level[0], S.level[2]); }
    for (int i = 0; i < bx; i++) { double s = 0; int m = 0; for (int k = i - w; k <= i + w; k++) if (k >= 0 && k < bx) { s += low[k]; m++; } line_[i] = begun ? line_[i] + .15 * (s / m - line_[i]) : s / m; } begun = 1;
    for (int i = 0; i < bx; i++) lean_[i] = i + 1 < bx ? (line_[i + 1] - line_[i]) / S.dp : 0;
}

static void forces(void) {
    const R hinv = 1.f / h, rc2 = 4 * h * h, kf = -5.f * 21.f / (16.f * M_PI * h*h*h) / (h * h), eta = .01f * h * h, rg = RHO * G, wv = S.dp * S.dp * S.dp, spare = S.spare;
    #pragma omp parallel
    { static _Thread_local Buf bf;
    #pragma omp for schedule(dynamic, 256)
    for (int i = 0; i < n; i++) {
        const R xi = f[X][i], yi = f[Y][i], zi = f[Z][i], ui = f[U][i], vi = f[V][i], wi = f[W][i], pi = f[P][i], mi = mu[i], ri = 1.f / f[D][i]; V8 fx = {0}, fy = {0}, fz = {0}, ss = {0}, cx = {0}, cy = {0}, cz = {0}, kx = {0}, ky = {0}, kz = {0}, held = {0}; const R along = fminf(fmaxf((xi - (R)S.xa) / (R)S.dp - .5f, 0), bx - 1.001f), lean = lean_[(int)along], p2 = 2 * rg * (line_[(int)along] + (along - (int)along) * lean * (R)S.dp - spare - zi); int one[2] = {0, 0}, two[2] = {0, 0}, na = nf[i], nz = nw[i]; const int *A = lf[i], *B = lw[i];
        const R *w[9] = { f[X], f[Y], f[Z], f[U], f[V], f[W], f[P], room, mu }, *g[3] = { b[BX], b[BY], b[BZ] };
        if (slot[i] >= 0) { const int *K = pick + (size_t)slot[i] * 2 * MAXN; for (int k = 0; k < 9; k++) { fetch(w[k], K, bf[k], k ? 0 : 1e6f); w[k] = bf[k]; } for (int k = 0; k < 3; k++) { fetch(g[k], K + MAXN, bf[12 + k], k ? 0 : 1e6f); g[k] = bf[12 + k]; } one[1] = K[0]; two[1] = K[MAXN]; A = one; B = two; na = nz = 1; }
        EACH(na, A) { NEAR(w); const V8 du = ui - AT8(w[3] + j), dv = vi - AT8(w[4] + j), dw = wi - AT8(w[5] + j), vf = AT8(w[7] + j) * F, pr = -vf * (pi + AT8(w[6] + j)), k2 = vf * r2 / (r2 + eta), vs = (mi + AT8(w[8] + j)) * k2;
            fx += pr * rx + vs * du; fy += pr * ry + vs * dv; fz += pr * rz + vs * dw; ss -= k2 * (du*du + dv*dv + dw*dw);
            const V8 st = vf * (p2 + rg * (rz - lean * rx)); cx += vf * rx; cy += vf * ry; cz += vf * rz; held -= vf * r2; kx += st * rx; ky += st * ry; kz += st * rz; }
        EACH(nz, B) { NEAR(g); const V8 up = pi + rg * rz, pw = (V8)((I8)up & (up > 0)), pr = -wv * (pi + pw) * F; fx += pr * rx; fy += pr * ry; fz += pr * rz;
            const V8 vf = wv * F, st = vf * (p2 + rg * (rz - lean * rx)); cx += vf * rx; cy += vf * ry; cz += vf * rz; held -= vf * r2; kx += st * rx; ky += st * ry; kz += st * rz; }
        ax[i] = total(fx) * ri; ay[i] = total(fy) * ri; az[i] = total(fz) * ri - G; hx[i] = hy[i] = hz[i] = 0; deep_[i] = 0;
        const R under = (top_[bedat(xi, yi)] - zi) / h - 1.5f; const R round_ = (total(held) / 3 - .8f) * 10;                       /* 1 when a grain has water or wall all round it, less at a surface or in spray */
        if (under > 0 && round_ > 0) { const R fade = fminf(under, 1) * fminf(round_, 1), c = S.calm * fade; ax[i] += c * (ri * total(kx) - G * lean); deep_[i] = fade; ay[i] += c * ri * total(ky); az[i] += c * (ri * total(kz) + G);          /* well under the surface: leave the still-water push out, exactly as gravity is */
            R gx_ = total(cx), gy_ = total(cy), gz_ = total(cz), sp = sqrtf(ui*ui + vi*vi + wi*wi) + .05f, k = -S.even * fade * h * sp, m = sqrtf(gx_*gx_ + gy_*gy_ + gz_*gz_) * h * S.even; if (m > .5f) k *= .5f / m; hx[i] = k * gx_; hy[i] = k * gy_; hz[i] = k * gz_; } s2[i] = fmaxf(total(ss), 0);
    } }
}

static void density(double dt) {
    const R hinv = 1.f / h, rc2 = 4 * h * h, w0 = 21.f / (16.f * M_PI * h*h*h), kf = -5.f * w0 / (h * h), eta = .01f * h * h, dc = 2 * S.delta * h * S.c0, hy = RHO * G / cs2, w1 = S.ws[0], w2 = S.ws[1], wv = S.dp * S.dp * S.dp;
    #pragma omp parallel
    { static _Thread_local Buf bf;
    #pragma omp for schedule(dynamic, 256)
    for (int i = 0; i < n; i++) {
        const R xi = f[X][i], yi = f[Y][i], zi = f[Z][i], ui = f[U][i], vi = f[V][i], wi = f[W][i], di = f[D][i], c1 = cm[i], c2 = csa[i], ki = mu[i]; V8 r = {0}, dif = {0}, e1 = {0}, e2 = {0}, sum = {0}, side = {0}; const V8 C1 = c1 + (V8){0}, C2 = c2 + (V8){0}; int one[2] = {0, 0}, two[2] = {0, 0}, na = nf[i], nz = nw[i]; const int *A = lf[i], *B = lw[i];
        const R *w[11] = { f[X], f[Y], f[Z], f[U], f[V], f[W], f[D], room, mu, cm, csa }, *g[4] = { b[BX], b[BY], b[BZ], b[BU] };
        if (slot[i] >= 0) { const int *K = pick + (size_t)slot[i] * 2 * MAXN; for (int k = 0; k < 11; k++) { fetch(w[k], K, bf[k], k ? 0 : 1e6f); w[k] = bf[k]; } for (int k = 0; k < 4; k++) { fetch(g[k], K + MAXN, bf[11 + k], k ? 0 : 1e6f); g[k] = bf[11 + k]; } one[1] = K[0]; two[1] = K[MAXN]; A = one; B = two; na = nz = 1; }
        EACH(na, A) { NEAR(w); const V8 vol = AT8(w[7] + j), dj = AT8(w[6] + j), vf = vol * F; sum += vol * dj * t3 * t * (5.f - 4.f * t); r += vf * ((ui - AT8(w[3] + j)) * rx + (vi - AT8(w[4] + j)) * ry + (wi - AT8(w[5] + j)) * rz); dif -= vf * ((dj - di) - hy * rz);
            const V8 d1 = AT8(w[9] + j), d2 = AT8(w[10] + j), kd = vf * (ki + AT8(w[8] + j)) * r2 / (r2 + eta), fall = 2.f * vf * rz; const I8 above = rz > 0;                          /* fall < 0 for a higher grain i; 2q + 1 = 5 - 4t */
            e1 += kd * (c1 - d1) + fall * w1 * PICK(above, C1, d1); e2 += kd * (c2 - d2) + fall * w2 * PICK(above, C2, d2); }
        EACH(nz, B) { NEAR(g); side += t3 * t * (5.f - 4.f * t); r += F * ((ui - AT8(g[3] + j)) * rx + vi * ry + wi * rz) * wv; }
        dd[i] = di * total(r) + dc * total(dif); full[i] = (total(sum) + total(side) * wv * di) * w0; q1[i] = total(e1); q2[i] = total(e2);
    } }
}

/* ---- bed: shear, erosion, settling, bed load ---- */
static double ledger[6];                                                       /* 0 1 eroded, 2 3 settled, 4 5 rolled out of the map */
static void bedstep(double dt, double t) {
    int N = bx * by; double near = 1.3 * S.dp, z0 = S.ks / 30, w = fmin(dt / .3, 1), dg = 1.65 * 9.81 * S.d50, star = S.d50 * pow(1.65 * 9.81 / 1e-12, 1. / 3), crit = (star < 4 ? .24 / star : star < 10 ? .14 * pow(star, -.64) : .04 * pow(star, -.1)) * dg * RHO;
    memset(cnt, 0, N * sizeof(double)); memset(cb, 0, 2 * N * sizeof(double)); static double *su, *sv, *sz; if (!su) { su = malloc(N * 8); sv = malloc(N * 8); sz = malloc(N * 8); } memset(su, 0, N * 8); memset(sv, 0, N * 8); memset(sz, 0, N * 8);
    #pragma omp parallel for
    for (int i = 0; i < n; i++) { int c = bedat(f[X][i], f[Y][i]); bcell[i] = f[Z][i] - zb[c] < near ? c : -1; }
    for (int i = 0; i < n; i++) { int c = bcell[i]; if (c < 0) continue; double v = f[VOL][i]; cnt[c] += v; cb[c][0] += f[MUD][i]; cb[c][1] += f[SAND][i]; }
    static double *sn; if (!sn) sn = malloc(N * 8); memset(sn, 0, N * 8); double at = fmax(.5, .75 * S.dp), wide = fmax(.6 * S.dp, .15);                /* read the speed at one height, so that shear does not hang on the size of the grains */
    for (int i = 0; i < n; i++) { int c = bedat(f[X][i], f[Y][i]); double hg = f[Z][i] - zb[c]; if (fabs(hg - at) > wide) continue; double v = f[VOL][i]; sn[c] += v; su[c] += v * f[U][i]; sv[c] += v * f[V][i]; sz[c] += v * hg; }
    static double (*gain)[2]; if (!gain) gain = malloc(N * 16); double er[2] = {0, 0}, se[2] = {0, 0}, A = S.dp * S.dp;
    #pragma omp parallel for reduction(+:er[:2], se[:2])
    for (int c = 0; c < N; c++) { gain[c][0] = gain[c][1] = 1e30; tau[c] = 0; if (!wetbed[c] || cnt[c] <= 0) { continue; }
        double hgt = at; if (sn[c] > 0) { ub[c] += w * (su[c] / sn[c] - ub[c]); vb[c] += w * (sv[c] / sn[c] - vb[c]); hgt = sz[c] / sn[c]; } double sp = hypot(ub[c], vb[c]), us = KAPPA * sp / log(fmax(hgt / z0, 3)); tau[c] = RHO * us * us; if (t < S.ramp) { gain[c][0] = cb[c][0]; gain[c][1] = cb[c][1]; continue; }
        double T = tau[c] / crit - 1, up[2] = {0, 0}, fall[2]; if (T > 0) up[1] = .00033 * 2650 * sqrt(dg) * pow(star, .3) * pow(T, 1.5) * dt;                  /* van Rijn 1984 */
        double dug = 0, left = dt; int bound = native[c][0] > .1 * (native[c][0] + native[c][1]);      /* firm mud holds its sand: it comes out only as the mud does */
        if (tau[c] > S.tau_fresh && fresh[c][0] > 0) { double rate = S.m_fresh * (tau[c] / S.tau_fresh - 1), m = fmin(rate * dt, fresh[c][0]); up[0] = m; left = dt - m / rate; }
        if (left > 1e-12 && tau[c] > S.tau_native && native[c][0] > 0 && fresh[c][0] - up[0] <= 1e-9) { double m = fmin(S.m_native * (tau[c] / S.tau_native - 1) * left, native[c][0]); up[0] += m; dug = m; }
        double sandfree = fresh[c][1] + (!bound && fresh[c][0] - up[0] < 5 ? native[c][1] : 0), surf = fresh[c][0] + fresh[c][1] > 1 ? fresh[c][1] / (fresh[c][0] + fresh[c][1]) : native[c][1] / fmax(native[c][0] + native[c][1], 1e-9); up[1] = fmin(up[1] * surf, sandfree) + (bound ? fmin(dug * native[c][1] / native[c][0], native[c][1]) : 0);
        double cap = .1 * 2650 * cnt[c]; for (int k = 0; k < 2; k++) { up[k] = fmin(up[k] * A, cap); fall[k] = cb[c][k] / cnt[c] * S.ws[k] * dt * A; if (k == 0) fall[k] *= fmax(1 - tau[c] / S.tau_dep, 0); fall[k] = fmin(fall[k], cb[c][k]);
            double net = (fall[k] - up[k]) / A; gain[c][k] = cb[c][k] + up[k] - fall[k]; er[k] += up[k]; se[k] += fall[k];
            fresh[c][k] += net; if (fresh[c][k] < 0) { native[c][k] += fresh[c][k]; fresh[c][k] = 0; } } }
    #pragma omp parallel for
    for (int i = 0; i < n; i++) { int c = bcell[i]; if (c < 0 || gain[c][0] > 1e29) continue; double w1 = f[VOL][i] / cnt[c];                                    /* what enters is shared by volume; what falls comes off each in proportion */
        for (int k = 0; k < 2; k++) { double was = cb[c][k], now = gain[c][k]; R *q = &f[MUD + k][i]; *q = now > was ? *q + (now - was) * w1 : (was > 0 ? *q * now / was : 0); } }
    ledger[0] += er[0]; ledger[1] += er[1]; ledger[2] += se[0]; ledger[3] += se[1];
    if (t >= S.ramp) {                                                                                                                                          /* sand rolling along the bed, Meyer-Peter and Muller, upwind */
        static double (*q)[2]; if (!q) q = malloc(N * 16); 
        #pragma omp parallel for
        for (int c = 0; c < N; c++) { double th = tau[c] / (RHO * dg) - crit / (RHO * dg), have = fresh[c][1] + (fresh[c][0] < 5 && native[c][0] <= .1 * (native[c][0] + native[c][1]) ? native[c][1] : 0), sp = hypot(ub[c], vb[c]); q[c][0] = q[c][1] = 0; if (th <= 0 || sp < 1e-6 || have <= 0 || !wetbed[c]) continue;
            double surf = fresh[c][0] + fresh[c][1] > 1 ? fresh[c][1] / (fresh[c][0] + fresh[c][1]) : native[c][1] / fmax(native[c][0] + native[c][1], 1e-9), qb = 8 * pow(th, 1.5) * sqrt(dg) * S.d50 * 2650 * surf; qb = fmin(qb, .2 * have * S.dp / dt); q[c][0] = qb * ub[c] / sp; q[c][1] = qb * vb[c] / sp; }
        for (int i = 0; i < bx; i++) for (int j = 0; j < by; j++) { int c = i * by + j; for (int k = 0; k < 2; k++) { int d = k ? c + 1 : c + by; if ((k ? j + 1 >= by : i + 1 >= bx) || !wetbed[c] || !wetbed[d]) continue; double s = (zb[d] - zb[c]) / S.dp, a = q[c][k], e = q[d][k], fl = (a > 0 ? a : 0) + (e < 0 ? e : 0); fl *= fl > 0 ? fmax(1 - 1.5 * s, 0) : fmax(1 + 1.5 * s, 0);
                double m = fl * dt / S.dp; int from = m > 0 ? c : d, onto = m > 0 ? d : c; m = fabs(m); fresh[from][1] -= m; if (fresh[from][1] < 0) { native[from][1] += fresh[from][1]; fresh[from][1] = 0; } fresh[onto][1] += m; } } }
}
static double *base; static void heights(void) {                               /* bed height from what lies on the hard bottom; then let steep slopes slump */
    int N = bx * by;
    for (int pass = 0; pass < 3; pass++) {
        #pragma omp parallel for
        for (int c = 0; c < N; c++) zb[c] = base[c] + (fresh[c][0] + native[c][0]) / S.dens_mud + (fresh[c][1] + native[c][1]) / S.dens_sand;
        if (pass == 2) break;
        for (int i = 0; i < bx; i++) for (int j = 0; j < by; j++) { int c = i * by + j; for (int k = 0; k < 2; k++) { int d = k ? c + 1 : c + by; if ((k ? j + 1 >= by : i + 1 >= bx) || !wetbed[c] || !wetbed[d]) continue; double s = zb[d] - zb[c], ex = fabs(s) - .5 * S.dp; if (ex <= 0) continue; int a = s > 0 ? d : c, e = s > 0 ? c : d;
                double tot = fresh[a][0] / S.dens_mud + fresh[a][1] / S.dens_sand, take = fmin(ex * .2, tot * .9); if (tot <= 0) continue; for (int m = 0; m < 2; m++) { double q = fresh[a][m] * take / tot; fresh[a][m] -= q; fresh[e][m] += q; } } } }
}

/* A long wait, with one gate standing open. Particles stay put; a second small model takes over, averaged over the width: x along the lock, layers up.
   Muddy water is a little heavier than clear water, so it creeps in along the bed while clearer water leaves above. Swirl left by the jet dies away,
   keeps the water mixed meanwhile, and holds mud off the bed where it is still fast. Hydrostatic, rigid surface, no net flow since the far gate is shut. */
#define LAYERS 16
#define PUSH 2.2                                                             /* set so that the share of water swapped follows tanh(c T / 2 L), c = sqrt(g' H) / 2, as measured in sea locks; layers alone give two thirds of it */
static double limited(double a, double b) { return a * b > 0 ? 2 * a * b / (a + b) : 0; }
static void creep(int nx, double dx, const double *B, const double *H, const double *shut, double T, double tail, double *C, double *swirl, double *down) {
    /* B half width, H depth, shut[i] 1 if the face right of column i is a closed gate, 2 if it is the open one, which closes over the last `tail` s; C[nx][LAYERS][2] kg/m3; down[nx][2] kg/m2 */
    #define U_(i, k) u[(i) * LAYERS + (k)]
    #define C_(i, k, s) C[((i) * LAYERS + (k)) * 2 + (s)]
    double *u = calloc((nx + 1) * LAYERS, 8), *un = calloc((nx + 1) * LAYERS, 8), *P = calloc(nx * LAYERS, 8), *w = calloc(nx * (LAYERS + 1), 8), *nu = calloc(nx * (LAYERS + 1), 8), *D = calloc(nx * LAYERS * 2, 8), *Bf = calloc(nx + 1, 8); const double cd = .0025, sub = 1 - RHO / 2650;
    for (double t = 0; t < T - 1e-6;) {
        double fast = 1e-3, up = 1e-9, big = 0, thin = 1e9, stiff = 1e-9;
        for (int i = 0; i < nx; i++) { double top = 0, sum = 0; for (int k = 0; k < LAYERS; k++) { double c = C_(i, k, 0) + C_(i, k, 1); top = fmax(top, c); sum += c; } big = fmax(big, sqrt(PUSH * G * sub * top / RHO * H[i])); thin = fmin(thin, H[i] / LAYERS); }
        for (int i = 0; i <= nx; i++) { Bf[i] = i == 0 || i == nx || shut[i - 1] == 1 ? 0 : fmin(B[i - 1], B[i]) * (shut[i - 1] == 2 && t > T - tail ? fmax((T - t) / tail, 0) : 1); for (int k = 0; k < LAYERS; k++) fast = fmax(fast, fabs(U_(i, k))); }
        for (int i = 0; i < nx; i++) { double dz = H[i] / LAYERS, us = sqrt(cd) * swirl[i]; for (int k = 1; k < LAYERS; k++) { double a = .5 * (U_(i, k) + U_(i + 1, k)), b = .5 * (U_(i, k - 1) + U_(i + 1, k - 1)), sh = (a - b) / dz, n2 = G * sub / RHO * (C_(i, k - 1, 0) + C_(i, k - 1, 1) - C_(i, k, 0) - C_(i, k, 1)) / dz, l = fmin(KAPPA * fmin(k, LAYERS - k) * dz, .03 * H[i]), ri = fmax(n2, 0) / (sh * sh + 1e-8);
                nu[i * (LAYERS + 1) + k] = 1e-5 + .067 * us * H[i] / (1 + 10 * fmax(n2, 0) * H[i] * H[i] / (us * us + 1e-6) * .01) + l * l * fabs(sh) / pow(1 + 10 * ri, 1.5); stiff = fmax(stiff, nu[i * (LAYERS + 1) + k]); }
            double q = 0; w[i * (LAYERS + 1)] = 0; for (int k = 0; k < LAYERS; k++) { q -= (Bf[i + 1] * U_(i + 1, k) - Bf[i] * U_(i, k)) * dz / (dx * B[i]); w[i * (LAYERS + 1) + k + 1] = k + 1 == LAYERS ? 0 : q; up = fmax(up, fabs(q)); } }
        double dt = fmin(fmin(.35 * dx / (fast + big), .35 * thin / (up + S.ws[1])), fmin(.2 * thin * thin / stiff, 5)); dt = fmin(dt, T - t);
        /* mud and sand: carried, sinking, mixed */
        memset(D, 0, nx * LAYERS * 16);
        for (int s = 0; s < 2; s++) {
            for (int i = 1; i < nx; i++) if (Bf[i] > 0) for (int k = 0; k < LAYERS; k++) { double v = U_(i, k); int a = v > 0 ? i - 1 : i, o = v > 0 ? i : i - 1, z = 2 * a - o; double here = C_(a, k, s), g = z >= 0 && z < nx && Bf[v > 0 ? a : a + 1] > 0 ? limited(here - C_(z, k, s), C_(o, k, s) - here) : 0, q = v * Bf[i] * dt / dx * (here + .5 * (1 - fabs(v) * dt / dx) * g) ; D[((i - 1) * LAYERS + k) * 2 + s] -= q / B[i - 1]; D[(i * LAYERS + k) * 2 + s] += q / B[i]; }
            for (int i = 0; i < nx; i++) { double dz = H[i] / LAYERS; for (int k = 1; k < LAYERS; k++) { double v = w[i * (LAYERS + 1) + k] - S.ws[s]; int a = v > 0 ? k - 1 : k, o = v > 0 ? k : k - 1, z = 2 * a - o; double here = C_(i, a, s), g = z >= 0 && z < LAYERS ? limited(here - C_(i, z, s), C_(i, o, s) - here) : 0, q = dt / dz * (v * (here + .5 * (1 - fabs(v) * dt / dz) * g) - nu[i * (LAYERS + 1) + k] * (C_(i, k, s) - C_(i, k - 1, s)) / dz); D[(i * LAYERS + k - 1) * 2 + s] -= q; D[(i * LAYERS + k) * 2 + s] += q; }
                double ub_ = .5 * (U_(i, 0) + U_(i + 1, 0)), calm = s ? 1 : fmax(1 - RHO * cd * (swirl[i] * swirl[i] + ub_ * ub_) / S.tau_dep, 0), fall = S.ws[s] * C_(i, 0, s) * calm * dt; D[(i * LAYERS) * 2 + s] -= fall / dz; down[i * 2 + s] += fall; } }
        /* water: pushed by the weight of mud above, slowed by the bed, no net flow at any section */
        for (int i = 0; i < nx; i++) { double p = 0, dz = H[i] / LAYERS; for (int k = LAYERS - 1; k >= 0; k--) { double b = PUSH * G * sub / RHO * (C_(i, k, 0) + C_(i, k, 1)) * dz; P[i * LAYERS + k] = p + .5 * b; p += b; } }
        for (int i = 1; i < nx; i++) { if (Bf[i] <= 0) { for (int k = 0; k < LAYERS; k++) U_(i, k) = un[i * LAYERS + k] = 0; continue; } double dz = .5 * (H[i] + H[i - 1]) / LAYERS, mean = 0;
            for (int k = 0; k < LAYERS; k++) { double v = U_(i, k), W = .5 * (w[(i - 1) * (LAYERS + 1) + k] + w[(i - 1) * (LAYERS + 1) + k + 1] + w[i * (LAYERS + 1) + k] + w[i * (LAYERS + 1) + k + 1]) / 2, nb = k ? .5 * (nu[(i - 1) * (LAYERS + 1) + k] + nu[i * (LAYERS + 1) + k]) : 0, na = k < LAYERS - 1 ? .5 * (nu[(i - 1) * (LAYERS + 1) + k + 1] + nu[i * (LAYERS + 1) + k + 1]) : 0, lo_ = k ? U_(i, k - 1) : v, hi_ = k < LAYERS - 1 ? U_(i, k + 1) : v;
                double sl = v - U_(i - 1, k), sr = U_(i + 1, k) - v, slope = v > 0 ? sl + .5 * (limited(sl, sr) - limited(i > 1 ? U_(i - 1, k) - U_(i - 2, k) : 0, sl)) : sr - .5 * (limited(sr, i < nx - 1 ? U_(i + 2, k) - U_(i + 1, k) : 0) - limited(sl, sr));
                double a = -(P[i * LAYERS + k] - P[(i - 1) * LAYERS + k]) / dx - v * slope / dx - W * (W > 0 ? v - lo_ : hi_ - v) / dz + (na * (hi_ - v) - nb * (v - lo_)) / (dz * dz); v += a * dt; if (k == 0) v /= 1 + cd * (fabs(v) + swirl[i]) * dt / dz; v /= 1 + cd * (fabs(v) + swirl[i]) * dt / B[i]; un[i * LAYERS + k] = v; mean += v / LAYERS; }
            for (int k = 0; k < LAYERS; k++) un[i * LAYERS + k] -= mean; }
        double *q = u; u = un; un = q; for (int k = 0; k < nx * LAYERS * 2; k++) C[k] = fmax(C[k] + D[k], 0);
        for (int i = 0; i < nx; i++) swirl[i] /= 1 + dt * swirl[i] * (cd / H[i] + 1.8 / (2 * B[i]));                                  /* friction, and eddies breaking up; 1.8 fits interFoam after a filling, 36 to 56 s */
        t += dt; }
    free(u); free(un); free(P); free(w); free(nu); free(D); free(Bf);
}

static double level_near(double x0, double x1);
static void rest(double T, double tail) {
    int each = (int)ceil(.45 / S.dp), nx = bx / each; double dx = S.dp * each, A = S.dp * S.dp, *B = calloc(nx, 8), *H = calloc(nx, 8), *shut = calloc(nx, 8), *C = calloc(nx * LAYERS * 2, 8), *room_ = calloc(nx * LAYERS, 8), *sw = calloc(nx, 8), *sv = calloc(nx, 8), *down = calloc(nx * 2, 8), before[2] = {0, 0}, after[2] = {0, 0}; int *at = malloc(n * sizeof(int)); nx = nx < 1 ? 1 : nx;
    double mid[3] = { level_near(gx[0] - 12, gx[0] - 2), level_near(gx[0] + 2, gx[1] - 2), level_near(gx[1] + 2, gx[1] + 12) };
    for (int i = 0; i < nx; i++) { double x = S.xa + (i + .5) * dx, next = x + dx; int reach = x < gx[0] ? 0 : x < gx[1] ? 1 : 2; if (reach != 1 && gateo[reach / 2] > .5) mid[reach] = mid[1]; B[i] = fabs(x) < S.xl ? S.chalf : S.half; H[i] = fmax(mid[reach] - S.floor, S.dp); for (int g = 0; g < NG; g++) if ((x - gx[g]) * (next - gx[g]) <= 0) shut[i] = gateo[g] > .5 ? 2 : 1; }
    double *mu_ = calloc(bx * by, 8), *mv_ = calloc(bx * by, 8), *mm_ = calloc(bx * by, 8);
    for (int i = 0; i < n; i++) { int c = bedat(f[X][i], f[Y][i]), a = c / by / each; a = a < nx ? a : nx - 1; int k = (int)((f[Z][i] - S.floor) / H[a] * LAYERS); k = k < 0 ? 0 : k >= LAYERS ? LAYERS - 1 : k; at[i] = a; double v = f[VOL][i];
        /* a grain is thicker than a layer: spread it over the layers it covers */
        double z0 = fmax((f[Z][i] - S.floor - .5 * S.dp) / H[a] * LAYERS, 0), z1 = fmin((f[Z][i] - S.floor + .5 * S.dp) / H[a] * LAYERS, LAYERS); if (z1 - z0 < .01) { z0 = k; z1 = k + 1; }
        for (int q = (int)z0; q < LAYERS && q < z1; q++) { double part = (fmin(q + 1, z1) - fmax(q, z0)) / (z1 - z0); room_[a * LAYERS + q] += v * part; C[(a * LAYERS + q) * 2] += f[MUD][i] * part; C[(a * LAYERS + q) * 2 + 1] += f[SAND][i] * part; }
        before[0] += f[MUD][i]; before[1] += f[SAND][i]; mu_[c] += v * f[U][i]; mv_[c] += v * f[V][i]; mm_[c] += v; }
    for (int c = 0; c < bx * by; c++) if (mm_[c] > 0) { int a = c / by / each; a = a < nx ? a : nx - 1; sw[a] += (mu_[c] * mu_[c] + mv_[c] * mv_[c]) / mm_[c]; sv[a] += mm_[c]; }
    for (int i = 0; i < nx; i++) { sw[i] = sv[i] > 0 ? sqrt(sw[i] / sv[i]) : 0; for (int k = 0; k < LAYERS * 2; k++) { double v = room_[i * LAYERS + k / 2]; C[i * LAYERS * 2 + k] = v > 0 ? C[i * LAYERS * 2 + k] / v : k > 1 ? C[i * LAYERS * 2 + k - 2] : 0; } }
    for (int i = 0; i < nx; i++) { double full_ = 0; for (int k = 0; k < LAYERS; k++) full_ += room_[i * LAYERS + k]; if (full_ > .4 * B[i] * dx * H[i]) continue;      /* behind an end wall that has moved in there is no water */
        for (int k = 0; k < LAYERS * 2; k++) C[i * LAYERS * 2 + k] = 0; shut[i] = 1; if (i) shut[i - 1] = 1; }
    double held[2] = {0, 0}; for (int i = 0; i < nx; i++) for (int k = 0; k < LAYERS; k++) for (int s = 0; s < 2; s++) held[s] += C[(i * LAYERS + k) * 2 + s] * B[i] * dx * H[i] / LAYERS;
    creep(nx, dx, B, H, shut, T, tail, C, sw, down);
    double part[2]; for (int s = 0; s < 2; s++) part[s] = held[s] > 0 ? before[s] / held[s] : 0;                                        /* the small model's mud set to what the grains hold, to the gram */
    for (int c = 0; c < bx * by; c++) if (wetbed[c]) { int a = c / by / each; a = a < nx ? a : nx - 1; for (int s = 0; s < 2; s++) cb[c][s] = down[a * 2 + s] * part[s] * A; }
    double fell[2] = {0, 0}; for (int c = 0; c < bx * by; c++) if (wetbed[c]) for (int s = 0; s < 2; s++) fell[s] += cb[c][s];
    #pragma omp parallel for reduction(+:after[:2])
    for (int i = 0; i < n; i++) { int a = at[i]; double z = (f[Z][i] - S.floor) / H[a] * LAYERS - .5; int k = z < 0 ? 0 : z >= LAYERS - 1 ? LAYERS - 2 : (int)z; double r = fmin(fmax(z - k, 0), 1); for (int s = 0; s < 2; s++) { double c = C[(a * LAYERS + k) * 2 + s] * (1 - r) + C[(a * LAYERS + k + 1) * 2 + s] * r; f[MUD + s][i] = c * f[VOL][i]; after[s] += f[MUD + s][i]; } f[U][i] *= .05; f[V][i] *= .05; f[W][i] *= .05; }
    for (int s = 0; s < 2; s++) { double want = before[s] - fell[s], k = after[s] > 0 && want > 0 ? want / after[s] : 0;
        if (k == 0 && want != 0) { double r = fell[s] > 0 ? before[s] / fell[s] : 0; for (int c = 0; c < bx * by; c++) if (wetbed[c]) cb[c][s] *= r; fell[s] *= r; }
        #pragma omp parallel for
        for (int i = 0; i < n; i++) f[MUD + s][i] *= k; ledger[2 + s] += fell[s]; }
    for (int c = 0; c < bx * by; c++) if (wetbed[c]) for (int s = 0; s < 2; s++) fresh[c][s] += cb[c][s] / A;
    free(B); free(H); free(shut); free(C); free(room_); free(sw); free(sv); free(down); free(at); free(mu_); free(mv_); free(mm_); heights();
}

static double level_near(double x0, double x1) {                               /* mean surface height from the water volume standing over a strip */
    double vol = 0, ground = 0, area = 0; int m = lround((x1 - x0) / S.dp); double w = (x1 - x0) / m;                /* the ends move, so go by place, not by map cell */
    for (int i = 0; i < m; i++) for (int j = 0; j < by; j++) { double x = x0 + (i + .5) * w, y = (j + .5) * S.dp; if (inside(x, y)) { ground += zb[bedat(x, y)] * w * S.dp; area += w * S.dp; } }
    #pragma omp parallel for reduction(+:vol)
    for (int i = 0; i < n; i++) { double in = fmin(x1 - f[X][i], f[X][i] - x0) / S.dp + .5; if (in > 0 && f[Z][i] < S.top + .5) vol += f[M][i] / fmaxf(f[D][i], RHO) * fmin(in, 1); }       /* stretched water is not more water; a grain is one spacing wide, so it can lie partly in the strip */
    return area > 0 ? (ground + vol) / area : 0;
}

static void save(FILE *o, double t) {                                          /* map layers and the water near the centreline */
    int N = bx * by; static float *m; if (!m) m = malloc(N * 8 * 4); float (*L)[8] = (void *)m; double *a = calloc(N * 5, 8);
    for (int i = 0; i < n; i++) { int c = bedat(f[X][i], f[Y][i]); double v = f[VOL][i]; a[5*c] += v; a[5*c+1] += v * f[U][i]; a[5*c+2] += v * f[V][i]; a[5*c+3] += f[MUD][i]; a[5*c+4] += f[SAND][i]; }
    for (int c = 0; c < N; c++) { double v = fmax(a[5*c], 1e-9); L[c][0] = zb[c]; L[c][1] = zb[c] + a[5*c] / (S.dp * S.dp); L[c][2] = a[5*c+1] / v; L[c][3] = a[5*c+2] / v; L[c][4] = a[5*c+3] / v; L[c][5] = a[5*c+4] / v; L[c][6] = tau[c]; L[c][7] = wetbed[c]; } free(a);
    int k = 0; for (int i = 0; i < n; i++) k += f[Y][i] < S.slab; float head[8] = { t, gateo[0], gateo[1], k, wallpos[0], wallpos[1], 0, 0 }; fwrite(head, 4, 8, o); fwrite(L, 4, N * 8, o);
    float *q = malloc(k * 5 * 4), *w = q; for (int i = 0; i < n; i++) if (f[Y][i] < S.slab) { *w++ = f[X][i]; *w++ = f[Z][i]; *w++ = f[U][i]; *w++ = f[W][i]; *w++ = (f[MUD][i] + f[SAND][i]) / f[VOL][i]; } fwrite(q, 4, k * 5, o); free(q); fflush(o);
}

int main(int argc, char **argv) {
    if (argc == 14 && !strcmp(argv[1], "wait")) {                               /* one wait by itself: chamber length, canal length, half widths, depth, kg/m3 in chamber and canal, settling, calm limit, swirl, seconds, closing */
        double a[12]; for (int i = 0; i < 12; i++) a[i] = atof(argv[i + 2]); int m = ceil(a[0] / .5), c = ceil(a[1] / .5), nx = m + c; double dx = a[0] / m, *B = calloc(nx, 8), *H = calloc(nx, 8), *shut = calloc(nx, 8), *C = calloc(nx * LAYERS * 2, 8), *sw = calloc(nx, 8), *down = calloc(nx * 2, 8), mean = 0, fell = 0; S.ws[0] = a[7]; S.tau_dep = a[8];
        for (int i = 0; i < nx; i++) { B[i] = i < m ? a[2] : a[3]; H[i] = a[4]; sw[i] = a[9]; for (int k = 0; k < LAYERS; k++) C[(i * LAYERS + k) * 2] = i < m ? a[5] : a[6]; } shut[m - 1] = 2; creep(nx, dx, B, H, shut, a[10], a[11], C, sw, down);
        for (int i = 0; i < m; i++) { fell += down[i * 2] / m; for (int k = 0; k < LAYERS; k++) mean += C[(i * LAYERS + k) * 2] / m / LAYERS; } printf("%.6g %.6g\n", mean, fell); return 0; }
    if (argc < 4) return 2; FILE *in = fopen(argv[1], "r"); if (!in) return 2; static char text[65536]; text[0] = '\n'; size_t got = fread(text + 1, 1, sizeof text - 2, in); text[got + 1] = 0; fclose(in);
    #define GET(k, d) S.k = num(text, #k, d)
    GET(dp, .25); GET(xa, -50); GET(xb, 50); GET(half, 10); GET(chalf, 5); GET(xl, 21); GET(floor, -4); GET(top, 1.5); GET(c0, 40); GET(alpha, .01); GET(cs, .15); GET(delta, .1); GET(cfl, .45); GET(calm, 1); GET(even, 8); GET(spare, .5); GET(end, 90); GET(frame, 1); GET(log, .5); GET(ks, .003); GET(d50, 1.5e-4);
    GET(tau_dep, .1); GET(tau_fresh, .15); GET(tau_native, .5); GET(m_fresh, 5e-4); GET(m_native, 2e-4); GET(dens_mud, 400); GET(dens_sand, 1600); GET(slab, .5); GET(ramp, 4); S.threads = num(text, "threads", 0); if (S.threads) omp_set_num_threads(S.threads);
    list(text, "level", S.level, 3); list(text, "conc", &S.conc[0][0], 6); if (list(text, "ws", S.ws, 2) < 2) { S.ws[0] = 5e-4; S.ws[1] = .015; } for (int g = 0; g < NG; g++) { char k[16]; double kx[2]; snprintf(k, 16, "gate%d", g); list(text, k, kx, 2); gx[g] = kx[0]; kind[g] = kx[1]; snprintf(k, 16, "opening%d", g); nop[g] = list(text, k, &op[g][0][0], 2 * MAXT) / 2; } nhold = list(text, "hold", &hold[0][0], 3 * MAXT) / 3;
    double r = S.dp; h = 1.3 * r; cs2 = S.c0 * S.c0; skin = .3 * r; cs[0] = .5 * r; cs[1] = cs[2] = (2 * h + skin) / 2 * 1.001; shear0 = 0; bx = lround((S.xb - S.xa) / r); by = lround(S.half / r); int N = bx * by;
    zb = calloc(N, 8); zb0 = calloc(N, 8); base = calloc(N, 8); fresh = calloc(N, 16); native = calloc(N, 16); tau = calloc(N, 8); ub = calloc(N, 8); vb = calloc(N, 8); cnt = calloc(N, 8); cb = calloc(N, 16); wetbed = calloc(N, 1);
    in = fopen(argv[2], "rb"); if (!in || fread(base, 8, N, in) != (size_t)N || fread(fresh, 16, N, in) != (size_t)N || fread(native, 16, N, in) != (size_t)N) { fprintf(stderr, "cannot read the bed\n"); return 2; } fclose(in);
    for (int c = 0; c < N; c++) wetbed[c] = inside(S.xa + (c / by + .5) * r, (c % by + .5) * r); heights(); memcpy(zb0, zb, N * 8);

    /* water, stacked on the bed up to each pool's level */
    for (int turn = 0; turn < 2; turn++) { n = 0; for (int c = 0; c < N; c++) { if (!wetbed[c]) continue; double x = S.xa + (c / by + .5) * r, y = (c % by + .5) * r; int pool = x < gx[0] ? 0 : x < gx[1] ? 1 : 2;
            double lev = S.level[pool]; int k = lround((lev - zb[c]) / r); if (k < 1) continue; double s = (lev - zb[c]) / k; for (int q = 0; q < k; q++, n++) if (turn) { double z = zb[c] + (q + .5) * s; f[X][n] = x; f[Y][n] = y; f[Z][n] = z; f[D][n] = RHO * (1 + G * (lev - z) / cs2); f[VOL][n] = r * r * s; f[M][n] = f[D][n] * r * r * s; for (int m = 0; m < 2; m++) f[MUD + m][n] = S.conc[pool][m] * r * r * s; } }
        if (!turn) { cap = n + 32; for (int k = 0; k < FIELDS; k++) { f[k] = aligned_alloc(64, (cap * 4 + 63) / 64 * 64); g_[k] = aligned_alloc(64, (cap * 4 + 63) / 64 * 64); memset(f[k], 0, cap * 4); memset(g_[k], 0, cap * 4); for (int q = n; k == X && q < cap; q++) f[k][q] = g_[k][q] = 1e6f; } room = calloc(cap, 4); mu = calloc(cap, 4); cm = calloc(cap, 4); csa = calloc(cap, 4); ax = calloc(cap, 4); ay = calloc(cap, 4); az = calloc(cap, 4); dd = calloc(cap, 4); full = calloc(cap, 4); s2 = calloc(cap, 4); q1 = calloc(cap, 4); q2 = calloc(cap, 4); hx = calloc(cap, 4); hy = calloc(cap, 4); hz = calloc(cap, 4); deep_ = calloc(cap, 4); nf = calloc(cap, 4); nw = calloc(cap, 4); slot = calloc(cap, 4); lf = malloc((size_t)cap * sizeof *lf); lw = malloc((size_t)cap * sizeof *lw); pick = malloc((size_t)cap * 2 * MAXN * 4); bcell = calloc(cap, 4); } }

    /* walls: every grid cell in solid ground that touches the water space, the floor, gates and pistons */
    int L = 3, zn = lround((S.top - S.floor) / r) + 6; for (int turn = 0; turn < 2; turn++) { nbx = 0;
        #define ADD(a, b1, c1, p1) { if (turn) { home[0][nbx] = a; home[1][nbx] = b1; home[2][nbx] = c1; part[nbx] = p1; } nbx++; }
        int more = lround(8 / r); for (int i = -more; i < bx + more; i++) for (int j = -L; j < by + L; j++) { double x = S.xa + (i + .5) * r, y = (j + .5) * r; int wet = inside(x, y), touch = 0;     /* the canal runs on 8 m for the moving ends */
            if (!wet) for (int a = -L; a <= L && !touch; a++) for (int e = -L; e <= L; e++) if (inside(x + a * r, y + e * r)) { touch = 1; break; }
            if (wet) for (int k = 0; k < L; k++) ADD(x, y, -(k + .5) * r, 1)
            else if (touch) for (int k = -L - 8; k < zn; k++) ADD(x, y, S.floor + (k + .5) * r, 0) }
        for (int g = 0; g < NG; g++) for (int i = -L; i < L; i++) for (int j = 0; j < lround(S.chalf / r); j++) for (int k = 0; k < zn; k++) ADD(gx[g] + (i + .5) * r, (j + .5) * r, S.floor + (k + .5) * r, 2 + g)
        for (int e = 0; e < 2; e++) for (int i = 0; i < L; i++) for (int j = 0; j < by; j++) for (int k = -8; k < zn; k++) ADD(e ? S.xb + (i + .5) * r : S.xa - (i + .5) * r, (j + .5) * r, S.floor + (k + .5) * r, 10 + e)
        if (!turn) { for (int k = 0; k < 3; k++) home[k] = calloc(nbx, 4); part = calloc(nbx, 1); for (int k = 0; k < 8; k++) { b[k] = calloc(nbx + 32, 4); bs[k] = calloc(nbx + 32, 4); for (int q = nbx; k == BX && q < nbx + 32; q++) b[k][q] = bs[k][q] = 1e6f; } } }
    cell = malloc((n > nbx ? n : nbx) * sizeof(int)); lo[0] = S.xa - 9; lo[1] = -3 * r - cs[1]; lo[2] = S.floor - 12 * r - cs[2]; nc[0] = (S.xb + 9 - lo[0]) / cs[0] + 1; nc[1] = (S.half + 3 * r - lo[1]) / cs[1] + 2; nc[2] = (S.top + 6 * r + 2 - lo[2]) / cs[2] + 2; start = calloc((size_t)nc[0] * nc[1] * nc[2] + 3, 4); bstart = calloc((size_t)nc[0] * nc[1] * nc[2] + 3, 4);
    printf("%d water particles, %d wall particles\n", n, nbx); fflush(stdout); walls(); bin(n, f, FIELDS, g_, start); for (int k = 0; k < FIELDS; k++) { R *q = f[k]; f[k] = g_[k]; g_[k] = q; }

    char name[1024]; snprintf(name, 1024, "%s.frames", argv[3]); FILE *fr = fopen(name, "wb"); snprintf(name, 1024, "%s.log", argv[3]); FILE *lg = fopen(name, "w"); if (!fr || !lg) return 2; int hd[4] = { bx, by, n, 0 }; fwrite(hd, 4, 4, fr);
    fprintf(lg, "# t gate0 gate1 low chamber high flow0 flow1 mudwater sandwater mudeaten sandeaten mudset sandset umax chambermud chambersand\n"); double t = 0, nextf = 0, nextl = 0, umax = 0, begin = omp_get_wtime(), vol0[2] = {0, 0}, vt = 0, nextb = 0, moved = 1e9; long step = 0, sorts = 0; int hi = 0;
    while (t < S.end - 1e-9) {
        while (hi < nhold && t >= hold[hi][0]) { rest(hold[hi][1], hold[hi][2]); hi++; }
        double dt = S.cfl * h / (S.c0 + umax); if (t + dt > S.end) dt = S.end - t;
        for (int g = 0; g < NG; g++) gateo[g] = table(op[g], nop[g], t);
        if (moved > .5 * skin) { walls(); bin(n, f, FIELDS, g_, start); for (int k = 0; k < FIELDS; k++) { R *q = f[k]; f[k] = g_[k]; g_[k] = q; } if (lists()) { fprintf(stderr, "water bunched up at t = %g s\n", t); return 1; } moved = 0; sorts++; }
        #pragma omp parallel for
        for (int i = 0; i < n; i++) { f[P][i] = cs2 * (f[D][i] - RHO);
             room[i] = f[M][i] / f[D][i]; mu[i] = RHO * (S.alpha * S.c0 * h / 10 + f[NUT][i]); }
        if (step % 5 == 0) surface();
        forces(); umax = 0; double z0 = S.ks / 30, damp = t < S.ramp ? exp(-dt * 2 * (1 - t / S.ramp)) : 1;
        #pragma omp parallel for reduction(max:umax)
        for (int i = 0; i < n; i++) { double a = ax[i], e = ay[i], u = f[U][i], v = f[V][i], w = f[W][i]; int c = bedat(f[X][i], f[Y][i]); double hg = f[Z][i] - zb[c]; if (hg < S.dp) { double sp = hypot(u, v), k = KAPPA / log(fmax(hg / z0, 3)), dr = k * k * sp / S.dp; dr = 1 / (1 + dr * dt); u *= dr; v *= dr; }
            u = (u + a * dt) * damp; v = (v + e * dt) * damp; w = (w + az[i] * dt) * damp; f[U][i] = u; f[V][i] = v; f[W][i] = w; f[NUT][i] = S.cs * S.cs * S.dp * S.dp * sqrtf(s2[i]); double m = u*u + v*v + w*w; if (m > umax) umax = m; }
        umax = sqrt(umax); if (!(umax < .4 * S.c0)) { fprintf(stderr, "blew up at t = %g s\n", t); return 1; }
        #pragma omp parallel for
        for (int i = 0; i < n; i++) { cm[i] = f[MUD][i] / f[VOL][i]; csa[i] = f[SAND][i] / f[VOL][i]; mu[i] = f[NUT][i] + 1e-4; }
        density(dt);
        long bad = 0;
        #pragma omp parallel for reduction(+:bad)
        for (int i = 0; i < n; i++) { double x0 = f[X][i], tight = full[i] / 1.03 - f[D][i]; if (tight > 0) dd[i] += tight * 20; else if (deep_[i] > .99f) dd[i] += (full[i] / EVEN - f[D][i]) * 2;          /* density follows how closely the grains are really packed: at once if crushed, gently if not */
            f[D][i] = fmin(fmax(f[D][i] + dd[i] * dt, 0.9 * RHO), 1.2 * RHO); f[X][i] += (f[U][i] + hx[i]) * dt; f[Y][i] += (f[V][i] + hy[i]) * dt; f[Z][i] += (f[W][i] + hz[i]) * dt; R a = f[MUD][i] + q1[i] * dt * f[VOL][i], e = f[SAND][i] + q2[i] * dt * f[VOL][i]; f[MUD][i] = a; f[SAND][i] = e; int c = bedat(f[X][i], f[Y][i]); double under = zb[c] - f[Z][i]; if (under > 0) { f[Z][i] = zb[c] + .2 * S.dp; f[W][i] = 0; } bad += back(i, x0); }
        caught += bad;
        if (step % 5 == 0) { bedstep(5 * dt, t); }
        /* the ends move so that each approach acts as an endless canal at its own level */
        if (step % 10 == 0) for (int e = 0; e < 2; e++) { double x0 = e ? S.xb + wallpos[1] : S.xa + wallpos[0], lv = e ? level_near(x0 - 6, x0 - 2) : level_near(x0 + 2, x0 + 6), depth = S.level[e * 2] - S.floor, want = sqrt(G / depth) * (S.level[e * 2] - lv); want = fmax(fmin(want, 1), -1) * (t < S.ramp ? 0 : 1); wallv[e] += .3 * ((e ? -want : want) - wallv[e]); }
        for (int e = 0; e < 2; e++) wallpos[e] += wallv[e] * dt; push_ends(dt); moved += (umax + .1) * dt;
        t += dt; step++; if (t >= nextb) { heights(); nextb = t + .5; moved = 1e9; }
        if (t >= nextl) { nextl += S.log; double v[2] = {0, 0}, in_[3] = {0, 0, 0}, m1 = 0, m2 = 0; 
            #pragma omp parallel for reduction(+:v[:2], in_[:3], m1, m2)
            for (int i = 0; i < n; i++) { if (f[X][i] < gx[0]) v[0] += f[VOL][i]; if (f[X][i] > gx[1]) v[1] += f[VOL][i]; m1 += f[MUD][i]; m2 += f[SAND][i]; if (f[X][i] > gx[0] && f[X][i] < gx[1]) { in_[0] += f[VOL][i]; in_[1] += f[MUD][i]; in_[2] += f[SAND][i]; } }
            double q0 = vt > 0 ? 2 * (v[0] - vol0[0]) / (t - vt) : 0, qq = vt > 0 ? 2 * (vol0[1] - v[1]) / (t - vt) : 0; vol0[0] = v[0]; vol0[1] = v[1]; vt = t;
            fprintf(lg, "%.3f %.4f %.4f %.4f %.4f %.4f %.3f %.3f %.4f %.4f %.4f %.4f %.4f %.4f %.3f %.5f %.5f\n", t, gateo[0], gateo[1], level_near(gx[0] - 12, gx[0] - 2), level_near(gx[0] + 2, gx[1] - 2), level_near(gx[1] + 2, gx[1] + 12), q0, qq, m1, m2, ledger[0], ledger[1], ledger[2], ledger[3], umax, in_[1] / fmax(in_[0], 1e-9), in_[2] / fmax(in_[0], 1e-9)); fflush(lg); }
        if (t >= nextf) { save(fr, t); nextf += S.frame; }
        if (step % 2000 == 0) { double s = omp_get_wtime() - begin; printf("t = %.1f s, %ld steps, %.0f s, %.1f million particles a second, fastest %.1f m/s\n", t, step, s, step * (double)n / s / 1e6, umax); fflush(stdout); }
    }
    while (hi < nhold) { rest(hold[hi][1], hold[hi][2]); hi++; }
    save(fr, t); fclose(fr); fclose(lg); snprintf(name, 1024, "%s.bed", argv[3]); FILE *o = fopen(name, "wb"); fwrite(base, 8, N, o); fwrite(fresh, 16, N, o); fwrite(native, 16, N, o); fclose(o); printf("done %ld steps %.0f s, %ld grains put back out of solid ground, %ld sorts\n", step, omp_get_wtime() - begin, caught, sorts); return 0;
}
