/* SPDX-License-Identifier: GPL-3.0-or-later
   A steep rocky creek: weakly compressible SPH water over a height map of bedrock and boulders, with a thin
   layer of gravel that the flow can carry off, and loose cobbles that roll, slide and hit each other.

   x runs downstream, z is up. Water enters through a slot low in the wall at x = 0, at a set discharge, and falls
   off the end. The rock never moves. Gravel is a thickness on a map; cobbles are single stones.
   Usage: creekSph SETTINGS TERRAIN COBBLES OUT_PREFIX        (written and read by creek_sph.py)                  */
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
#define ROCK 2650.f
#define KAPPA 0.41f
typedef float R;

static struct { double dp, lx, ly, c0, cfl, alpha, cs, delta, even, end, frame, film0, film1, film, mean0, q, ramp, slot[4], ks_rock, ks_gravel, d50, crit, feed, cd, cl, grip, bed0, base; int threads, moving; } S;
static double num(const char *t, const char *k, double d) { char key[64]; snprintf(key, 64, "\n%s ", k); const char *p = strstr(t, key); return p ? atof(p + strlen(key)) : d; }

/* ---- ground: rock and gravel on a fine map ---- */
static int gx, gy; static double ge; static float *rock, *grav, *grav0, *top;              /* top = rock + gravel */
static inline R ground(R x, R y, R *nx, R *ny, R *nz) {
    R a = x / (R)ge - .5f, b = y / (R)ge - .5f; a = a < 0 ? 0 : a > gx - 1.001f ? gx - 1.001f : a; b = b < 0 ? 0 : b > gy - 1.001f ? gy - 1.001f : b; int i = a, j = b; a -= i; b -= j; const float *t = top + (size_t)i * gy + j;
    R z00 = t[0], z01 = t[1], z10 = t[gy], z11 = t[gy + 1], sx = ((z10 - z00) * (1 - b) + (z11 - z01) * b) / (R)ge, sy = ((z01 - z00) * (1 - a) + (z11 - z10) * a) / (R)ge, k = 1 / sqrtf(1 + sx*sx + sy*sy); if (nx) { *nx = -sx * k; *ny = -sy * k; *nz = k; }
    return (z00 * (1 - a) + z10 * a) * (1 - b) + (z01 * (1 - a) + z11 * a) * b; }
static inline int gcell(R x, R y) { int i = x / (R)ge, j = y / (R)ge; i = i < 0 ? 0 : i >= gx ? gx - 1 : i; j = j < 0 ? 0 : j >= gy ? gy - 1 : j; return i * gy + j; }

/* ---- water ---- */
#define FIELDS 10
enum { X, Y, Z, U, V, W, D, P, NUT, FED };                                                  /* FED: 1 while still being pushed in through the slot */
static int n, cap; static R *f[FIELDS], *o_[FIELDS], *ax, *ay, *az, *dd, *full, *vol, *hx, *hy, *hz; static int *cell;
static int nb, capb; static R *b[4], *bs[4];                                                /* rock and gravel seen by the water: x, y, z, volume */
static R h, cs2, lo[3]; static int nc[3], *start, *bstart; static double cs[3], skin;
#define RUNS 25
static int *nf, *nw, (*lf)[2 * RUNS], (*lw)[2 * RUNS];

static void bin(int count, R **a, int k_, R **o, int *st) {
    int N = nc[0] * nc[1] * nc[2]; memset(st, 0, (N + 2) * sizeof(int));
    #pragma omp parallel for
    for (int i = 0; i < count; i++) { int c[3]; for (int k = 0; k < 3; k++) { c[k] = (int)((a[k][i] - lo[k]) / cs[k]); c[k] = c[k] < 0 ? 0 : c[k] >= nc[k] ? nc[k] - 1 : c[k]; } cell[i] = (c[1] * nc[2] + c[2]) * nc[0] + c[0]; }
    for (int i = 0; i < count; i++) st[cell[i] + 2]++;
    for (int c = 0; c < N; c++) st[c + 2] += st[c + 1];
    static int *to; static int toc; if (toc < count) { to = realloc(to, count * sizeof(int)); toc = count; }
    for (int i = 0; i < count; i++) to[i] = st[cell[i] + 1]++;
    #pragma omp parallel for
    for (int k = 0; k < k_; k++) for (int i = 0; i < count; i++) o[k][to[i]] = a[k][i];
}

/* Fill the solid with grains three deep. A cell cut by the surface holds a grain as big as its solid part, so slopes stay smooth. */
static void walls(void) {
    const double r = S.dp; const int deep = 3, sub = (int)lround(r / ge), I0 = -4, I1 = (int)ceil(S.lx / r) + 3, J1 = (int)ceil(S.ly / r); static float *low, *high; static int ni; int c = 0; if (!low) { ni = I1 - I0 + 1; low = malloc(ni * J1 * 4); high = malloc(ni * J1 * 4); }
    #pragma omp parallel for
    for (int i = I0; i <= I1; i++) for (int j = 0; j < J1; j++) { float a = 1e9, m = -1e9; for (int p = 0; p < sub; p++) for (int q = 0; q < sub; q++) { float z = top[gcell((i + (p + .5) / sub) * r, (j + (q + .5) / sub) * r)]; a = fminf(a, z); m = fmaxf(m, z); } low[(i - I0) * J1 + j] = a; high[(i - I0) * J1 + j] = m; }
    for (int i = I0; i <= I1; i++) for (int j = 0; j < J1; j++) { float least = 1e9; for (int p = -deep; p <= deep; p++) for (int q = -deep; q <= deep; q++) { int a = i + p, e = j + q; if (a < I0 || a > I1 || e < 0 || e >= J1 || p * p + q * q > deep * deep + 1) continue; least = fminf(least, low[(a - I0) * J1 + e]); }
        int k0 = (int)floor(least / r) - deep, k1 = (int)floor(high[(i - I0) * J1 + j] / r); const double x = (i + .5) * r, y = (j + .5) * r;
        const int slot = x < 0, inside = slot && y > S.slot[0] && y < S.slot[1]; if (slot) { k1 = (int)((S.slot[3] + 6) / r); k0 = (int)floor(fmin(least, S.slot[2]) / r) - deep; }
        for (int k = k0; k <= k1; k++) { double z = (k + .5) * r, part = 0, zc = 0;
            if (slot) { if (inside && z > S.slot[2] && z < S.slot[3]) continue; part = 1; zc = z; }
            else { for (int p = 0; p < sub; p++) for (int q = 0; q < sub; q++) { double t = top[gcell((i + (p + .5) / sub) * r, (j + (q + .5) / sub) * r)] - k * r; t = t < 0 ? 0 : t > r ? r : t; part += t; zc += t * (k * r + .5 * t); } if (part < .03 * r * sub * sub) continue; zc /= part; part /= r * sub * sub; }
            if (c >= capb) { capb = capb ? capb * 3 / 2 : 400000; for (int q = 0; q < 4; q++) { b[q] = realloc(b[q], capb * 4); bs[q] = realloc(bs[q], capb * 4); } cell = realloc(cell, (capb > cap ? capb : cap) * sizeof(int)); }
            bs[0][c] = x; bs[1][c] = y; bs[2][c] = zc; bs[3][c] = part * r * r * r; c++; } }
    nb = c; bin(nb, bs, 4, b, bstart);
}

static inline int runs(const int *st, R x, R y, R z, R rl, int *o) {
    int m = 0, iy = (int)((y - lo[1]) / cs[1]), iz = (int)((z - lo[2]) / cs[2]); iy = iy < 0 ? 0 : iy >= nc[1] ? nc[1] - 1 : iy; iz = iz < 0 ? 0 : iz >= nc[2] ? nc[2] - 1 : iz;
    for (int a = iy > 1 ? iy - 2 : 0; a <= iy + 2 && a < nc[1]; a++) { double dy = a == iy ? 0 : a < iy ? y - (lo[1] + (a + 1) * cs[1]) : lo[1] + a * cs[1] - y; if (a == 0 || a == nc[1] - 1) dy = 0;
        for (int c = iz > 1 ? iz - 2 : 0; c <= iz + 2 && c < nc[2]; c++) { double dz = c == iz ? 0 : c < iz ? z - (lo[2] + (c + 1) * cs[2]) : lo[2] + c * cs[2] - z; if (c == 0 || c == nc[2] - 1) dz = 0; double left = rl * rl - dy * dy - dz * dz; if (left <= 0) continue;
            double w = sqrt(left); int i0 = (int)((x - w - lo[0]) / cs[0]), i1 = (int)((x + w - lo[0]) / cs[0]), row = (a * nc[2] + c) * nc[0]; i0 = i0 < 0 ? 0 : i0 >= nc[0] ? nc[0] - 1 : i0; i1 = i1 < 0 ? 0 : i1 >= nc[0] ? nc[0] - 1 : i1; int s0 = st[row + i0], e = st[row + i1 + 1]; if (e > s0) { o[2 * m] = s0; o[2 * m + 1] = e - s0; m++; } } }
    return m;
}
static void lists(void) {
    const R rl = 2 * h + skin;
    #pragma omp parallel for schedule(dynamic, 512)
    for (int i = 0; i < n; i++) { nf[i] = runs(start, f[X][i], f[Y][i], f[Z][i], rl, lf[i]); nw[i] = runs(bstart, f[X][i], f[Y][i], f[Z][i], rl, lw[i]); }
}

/* Neighbours are read eight at a time from sorted memory; `tail` blanks the places past the end of a run. */
typedef R V8 __attribute__((vector_size(32)));
typedef int I8 __attribute__((vector_size(32)));
typedef R U8 __attribute__((vector_size(32), aligned(4), may_alias));
typedef int J8 __attribute__((vector_size(32), aligned(4), may_alias));
#define AT8(p) ((V8)*(const U8 *)(p))
static const int tails[16] = { -1, -1, -1, -1, -1, -1, -1, -1, 0, 0, 0, 0, 0, 0, 0, 0 };
#define TAIL(left) (*(const J8 *)(tails + ((left) >= 8 ? 0 : 8 - (left))))
static inline V8 root(V8 a) {
#ifdef __AVX__
    return (V8)_mm256_sqrt_ps((__m256)a);
#else
    for (int k = 0; k < 8; k++) a[k] = sqrtf(a[k]);
    return a;
#endif
}
static inline V8 most(V8 a, V8 c) { I8 m = a > c; return (V8)(((I8)a & m) | ((I8)c & ~m)); }
static inline R total(V8 a) { return ((a[0] + a[1]) + (a[2] + a[3])) + ((a[4] + a[5]) + (a[6] + a[7])); }
#define EACH(count, list) for (int m_ = 0; m_ < (count); m_++) for (int j = (list)[2 * m_], left_ = (list)[2 * m_ + 1]; left_ > 0; left_ -= 8, j += 8)

static void forces(void) {
    const R sup = 4 * h * h, ih = 1 / (2 * h), w0 = 21 / (16 * (R)M_PI * h * h * h), kf = -5 * w0 / (h * h), eta = .01f * h * h, rg = RHO * G, av = S.alpha * h * S.c0;
    #pragma omp parallel for schedule(dynamic, 256)
    for (int i = 0; i < n; i++) { const R xi = f[X][i], yi = f[Y][i], zi = f[Z][i], ui = f[U][i], vi = f[V][i], wi = f[W][i], pi = f[P][i], ni = f[NUT][i], ri = 1 / f[D][i]; V8 fx = {0}, fy = {0}, fz = {0}, ss = {0}, cx = {0}, cy = {0}, cz = {0}, held = {0};
        EACH(nf[i], lf[i]) { V8 rx = xi - AT8(f[X] + j), ry = yi - AT8(f[Y] + j), rz = zi - AT8(f[Z] + j), r2 = rx*rx + ry*ry + rz*rz; I8 in = (r2 < sup) & TAIL(left_); V8 t = most(1 - root(r2) * ih, (V8){0}), F = (V8)((I8)(kf * t * t * t * AT8(vol + j)) & in);
            V8 du = ui - AT8(f[U] + j), dv = vi - AT8(f[V] + j), dw = wi - AT8(f[W] + j), pr = -F * (pi + AT8(f[P] + j)) * ri, bulk = av * (du*rx + dv*ry + dw*rz) / (r2 + eta) * F, sh = (ni + AT8(f[NUT] + j)) * F;
            fx += (pr + bulk) * rx + sh * du; fy += (pr + bulk) * ry + sh * dv; fz += (pr + bulk) * rz + sh * dw; ss -= F * (du*du + dv*dv + dw*dw); cx += F * rx; cy += F * ry; cz += F * rz; held -= F * r2; }
        EACH(nw[i], lw[i]) { V8 rx = xi - AT8(b[0] + j), ry = yi - AT8(b[1] + j), rz = zi - AT8(b[2] + j), r2 = rx*rx + ry*ry + rz*rz; I8 in = (r2 < sup) & TAIL(left_); V8 t = most(1 - root(r2) * ih, (V8){0}), F = (V8)((I8)(kf * t * t * t * AT8(b[3] + j)) & in);
            V8 pr = -F * (pi + most(pi + rg * rz, (V8){0})) * ri; fx += pr * rx; fy += pr * ry; fz += pr * rz; cx += F * rx; cy += F * ry; cz += F * rz; held -= F * r2; }
        ax[i] = total(fx); ay[i] = total(fy); az[i] = total(fz) - G; R s = total(ss); f[NUT][i] = (R)(S.cs * S.cs * S.dp * S.dp) * sqrtf(s > 0 ? s : 0); hx[i] = hy[i] = hz[i] = 0;
        R fade = (total(held) / 3 - .85f) * 10; if (fade > 0) { fade = fminf(fade, 1); R a = total(cx), c = total(cy), e = total(cz), sp = sqrtf(ui*ui + vi*vi + wi*wi) + .05f, k = -(R)S.even * fade * h * sp, m = sqrtf(a*a + c*c + e*e) * h * (R)S.even; if (m > .4f) k *= .4f / m; hx[i] = k * a; hy[i] = k * c; hz[i] = k * e; } }      /* nudge grains towards even spacing where water is all round */
}

static void density(void) {
    const R sup = 4 * h * h, ih = 1 / (2 * h), w0 = 21 / (16 * (R)M_PI * h * h * h), kf = -5 * w0 / (h * h), df = -2 * S.delta * h * S.c0, still = RHO * G / cs2;
    #pragma omp parallel for schedule(dynamic, 256)
    for (int i = 0; i < n; i++) { const R xi = f[X][i], yi = f[Y][i], zi = f[Z][i], ui = f[U][i], vi = f[V][i], wi = f[W][i], di = f[D][i]; V8 r = {0}, q = {0}, sum = {0};
        EACH(nf[i], lf[i]) { V8 rx = xi - AT8(f[X] + j), ry = yi - AT8(f[Y] + j), rz = zi - AT8(f[Z] + j), r2 = rx*rx + ry*ry + rz*rz, v = (V8)((I8)AT8(vol + j) & (r2 < sup) & TAIL(left_)), d = root(r2) * ih, t = most(1 - d, (V8){0}), t3 = t * t * t, F = kf * t3 * v;
            r += F * ((ui - AT8(f[U] + j)) * rx + (vi - AT8(f[V] + j)) * ry + (wi - AT8(f[W] + j)) * rz); q += df * F * (AT8(f[D] + j) - di - still * rz); sum += w0 * t3 * t * (4 * d + 1) * v * AT8(f[D] + j); }
        EACH(nw[i], lw[i]) { V8 rx = xi - AT8(b[0] + j), ry = yi - AT8(b[1] + j), rz = zi - AT8(b[2] + j), r2 = rx*rx + ry*ry + rz*rz, v = (V8)((I8)AT8(b[3] + j) & (r2 < sup) & TAIL(left_)), d = root(r2) * ih, t = most(1 - d, (V8){0}), t3 = t * t * t, F = kf * t3 * v; r += F * (ui * rx + vi * ry + wi * rz); sum += w0 * t3 * t * (4 * d + 1) * v * RHO; }
        full[i] = total(sum); dd[i] = di * total(r) + total(q); R tight = full[i] / 1.03f - di; if (tight > 0) dd[i] += tight * 20; }
}

/* ---- cobbles ---- */
static int m_; static double (*c_)[3], (*cv)[3], (*cw)[3], *cd_, (*cf)[3], (*cu)[3], *cwet, *calm, (*c0_)[3]; static char *awake; static int *head, *next; static double box; static int hx_, hy_;
static void soak(double dt) {                                                               /* the water each cobble feels, and the push it gives back */
    const R rl = 2 * h, ih = 1 / (2 * h), w0 = 21 / (16 * (R)M_PI * h * h * h);
    #pragma omp parallel for schedule(dynamic, 32)
    for (int k = 0; k < m_; k++) { int l[2 * RUNS], c = runs(start, c_[k][0], c_[k][1], c_[k][2], rl + skin, l); double s = 0, u[3] = {0, 0, 0}; const R x = c_[k][0], y = c_[k][1], z = c_[k][2];
        for (int q = 0; q < c; q++) for (int j = l[2 * q], e = j + l[2 * q + 1]; j < e; j++) { R rx = x - f[X][j], ry = y - f[Y][j], rz = z - f[Z][j], r2 = rx*rx + ry*ry + rz*rz; if (r2 >= rl * rl) continue; R d = sqrtf(r2) * ih, t = 1 - d; double w = w0 * t*t*t*t * (4 * d + 1) * vol[j]; s += w; u[0] += w * f[U][j]; u[1] += w * f[V][j]; u[2] += w * f[W][j]; }
        double wet = s / .55, D3 = cd_[k], A = M_PI / 4 * D3 * D3, m = ROCK * M_PI / 6 * D3 * D3 * D3; wet = wet > 1 ? 1 : wet; double rel[3], sp = 0, k_ = dt / .05; k_ = k_ > 1 ? 1 : k_; for (int q = 0; q < 3; q++) { u[q] = s > .02 ? u[q] / s : 0; cu[k][q] += k_ * (u[q] * (wet > 0) - cu[k][q]); rel[q] = cu[k][q] - cv[k][q]; sp += rel[q] * rel[q]; } cwet[k] += k_ * (wet - cwet[k]); sp = sqrt(sp);
        double drag = .5 * RHO * S.cd * A * cwet[k] * sp, most_ = m / dt * .3; if (drag > most_) drag = most_; for (int q = 0; q < 3; q++) cf[k][q] = drag * rel[q]; double level = rel[0] * rel[0] + rel[1] * rel[1]; cf[k][2] += .5 * RHO * S.cl * A * cwet[k] * level * (awake[k] ? .3 : 1) + cwet[k] * m * RHO / ROCK * G - m * G;
        if (s > .02) for (int q = 0; q < c; q++) for (int j = l[2 * q], e = j + l[2 * q + 1]; j < e; j++) { R rx = x - f[X][j], ry = y - f[Y][j], rz = z - f[Z][j], r2 = rx*rx + ry*ry + rz*rz; if (r2 >= rl * rl || f[FED][j] > .5f) continue; R d = sqrtf(r2) * ih, t = 1 - d; R a = -w0 * t*t*t*t * (4 * d + 1) / (R)s * (R)drag / RHO;       /* share of the push, per kg of water */
            #pragma omp atomic
            ax[j] += a * (R)rel[0];
            #pragma omp atomic
            ay[j] += a * (R)rel[1];
            #pragma omp atomic
            az[j] += a * (R)rel[2]; } }
}
static void stones(double dt) {
    if (!m_) return; double least = 1e9; for (int k = 0; k < m_; k++) least = fmin(least, cd_[k]); const double kn = 4e5; const double mk = ROCK * M_PI / 6 * least * least * least; int sub = (int)ceil(dt / (.1 * sqrt(mk / kn))); sub = sub < 1 ? 1 : sub; const double e = dt / sub; const int N = hx_ * hy_;
    for (int c = 0; c < N; c++) head[c] = -1;
    for (int k = 0; k < m_; k++) { int i = c_[k][0] / box, j = c_[k][1] / box; i = i < 0 ? 0 : i >= hx_ ? hx_ - 1 : i; j = j < 0 ? 0 : j >= hy_ ? hy_ - 1 : j; next[k] = head[i * hy_ + j]; head[i * hy_ + j] = k; }
    /* a cobble at rest stays put until the water beats its grip: sideways push against friction on what is left of its weight */
    for (int k = 0; k < m_; k++) { if (awake[k]) continue; R nx, ny, nz; double g = ground(c_[k][0], c_[k][1], &nx, &ny, &nz), into = cf[k][0] * nx + cf[k][1] * ny + cf[k][2] * nz, a = cf[k][0] - into * nx, c = cf[k][1] - into * ny, d = cf[k][2] - into * nz, gap = (c_[k][2] - g) * nz - cd_[k] / 2;
        if (gap > .02 * cd_[k] && calm[k] < 1e8) calm[k] = 0; if (sqrt(a*a + c*c + d*d) > S.grip * fmax(-into, 0) || calm[k] <= 0) { awake[k] = 1; calm[k] = .3; } }
    static int *who; if (!who) who = malloc(m_ * sizeof(int)); int busy = 0; for (int k = 0; k < m_; k++) if (awake[k]) who[busy++] = k;
    for (int s = 0; s < sub; s++) {
        #pragma omp parallel for schedule(dynamic, 16)
        for (int q_ = 0; q_ < busy; q_++) { int k = who[q_]; double r = cd_[k] / 2, m = ROCK * M_PI / 6 * 8 * r*r*r, I = .4 * m * r * r, F[3] = { cf[k][0], cf[k][1], cf[k][2] }, T[3] = {0, 0, 0}; R nx, ny, nz; double g = ground(c_[k][0], c_[k][1], &nx, &ny, &nz), damp = 2 * .5 * sqrt(kn * m);
            #define HIT(depth, n0, n1, n2, vx, vy, vz, wx, wy, wz, rb) { double vr[3] = { cv[k][0] - (vx), cv[k][1] - (vy), cv[k][2] - (vz) }, vn = vr[0]*(n0) + vr[1]*(n1) + vr[2]*(n2), fn = kn * (depth) - damp * vn; if (fn > 0) { double w[3] = { cw[k][0]*r + (wx)*(rb), cw[k][1]*r + (wy)*(rb), cw[k][2]*r + (wz)*(rb) }; \
                double t[3] = { vr[0] - vn*(n0) - (w[1]*(n2) - w[2]*(n1)), vr[1] - vn*(n1) - (w[2]*(n0) - w[0]*(n2)), vr[2] - vn*(n2) - (w[0]*(n1) - w[1]*(n0)) }, ts = sqrt(t[0]*t[0] + t[1]*t[1] + t[2]*t[2]) + 1e-9, ft = fmin(.6 * fn, .15 * m / e * ts) / ts; \
                F[0] += fn*(n0) - ft*t[0]; F[1] += fn*(n1) - ft*t[1]; F[2] += fn*(n2) - ft*t[2]; T[0] += r * ft * ((n1)*t[2] - (n2)*t[1]); T[1] += r * ft * ((n2)*t[0] - (n0)*t[2]); T[2] += r * ft * ((n0)*t[1] - (n1)*t[0]); \
                double ws = sqrt(cw[k][0]*cw[k][0] + cw[k][1]*cw[k][1] + cw[k][2]*cw[k][2]) + 1e-9, roll = fmin(.25 * r * fn, .3 * I * ws / e) / ws; for (int q = 0; q < 3; q++) T[q] -= roll * cw[k][q]; } }           /* rolling drag stands in for corners */
            double deep = r - (c_[k][2] - g) * nz; if (deep > 0) HIT(deep, nx, ny, nz, 0, 0, 0, 0, 0, 0, 0)
            int i = c_[k][0] / box, j = c_[k][1] / box; for (int a = i > 0 ? i - 1 : 0; a <= i + 1 && a < hx_; a++) for (int c = j > 0 ? j - 1 : 0; c <= j + 1 && c < hy_; c++) for (int l = head[a * hy_ + c]; l >= 0; l = next[l]) { if (l == k) continue; double d[3] = { c_[k][0] - c_[l][0], c_[k][1] - c_[l][1], c_[k][2] - c_[l][2] }, s2 = d[0]*d[0] + d[1]*d[1] + d[2]*d[2], reach = r + cd_[l] / 2; if (s2 >= reach * reach || s2 < 1e-12) continue; double len = sqrt(s2), deep2 = reach - len; HIT(deep2, d[0]/len, d[1]/len, d[2]/len, cv[l][0], cv[l][1], cv[l][2], cw[l][0], cw[l][1], cw[l][2], cd_[l]/2)
                if (!awake[l] && calm[l] < 1e8 && fabs(cv[k][0]) + fabs(cv[k][1]) + fabs(cv[k][2]) > .3) calm[l] = 0; }
            double heavy = m * (1 + .5 * cwet[k] * RHO / ROCK); for (int q = 0; q < 3; q++) { cv[k][q] += F[q] / heavy * e; cw[k][q] += T[q] / I * e; } }
        for (int q_ = 0; q_ < busy; q_++) { int k = who[q_]; for (int q = 0; q < 3; q++) c_[k][q] += cv[k][q] * e; } }
    for (int q_ = 0; q_ < busy; q_++) { int k = who[q_]; double sp = sqrt(cv[k][0]*cv[k][0] + cv[k][1]*cv[k][1] + cv[k][2]*cv[k][2]); if (sp < .04) calm[k] -= dt; else calm[k] = .3; 
        if (c_[k][0] > S.lx - .3 || c_[k][0] < 0 || c_[k][1] < 0 || c_[k][1] > S.ly) { calm[k] = 1e9; awake[k] = 0; c_[k][0] = c_[k][0] < 0 ? 0 : S.lx + 5; c_[k][2] = -99; memset(cv[k], 0, 24); memset(cw[k], 0, 24); }
        else if (calm[k] <= 0) { awake[k] = 0; calm[k] = 1; memset(cv[k], 0, 24); memset(cw[k], 0, 24); } }
}

/* ---- gravel ---- */
static int bx, by; static double *ub, *vb, *cnt; static double gone, came; static float *move_, *cover;
static inline int bedat(R x, R y) { int i = x / (R)S.dp, j = y / (R)S.dp; i = i < 0 ? 0 : i >= bx ? bx - 1 : i; j = j < 0 ? 0 : j >= by ? by - 1 : j; return i * by + j; }
/* Drag of the bed on the lowest layer of water, from the log law, and the speeds that give the push on the gravel. */
static void bottom(double dt) {
    static double *a, *c, *k_; int N = bx * by; if (!a) { a = malloc(N * 8); c = malloc(N * 8); k_ = malloc(N * 8); } memset(a, 0, N * 8); memset(c, 0, N * 8); memset(k_, 0, N * 8); const R r = S.dp; const R z0 = .5f * r;
    #pragma omp parallel for reduction(+:a[:N], c[:N], k_[:N])
    for (int i = 0; i < n; i++) { if (f[FED][i] > .5f) continue; R nx, ny, nz, g = ground(f[X][i], f[Y][i], &nx, &ny, &nz), d = (f[Z][i] - g) * nz; if (d > r) continue; int q = gcell(f[X][i], f[Y][i]); R ks = grav[q] > S.d50 ? S.ks_gravel : S.ks_rock, l = KAPPA / logf(fmaxf(30 * z0 / ks, 3)), un = f[U][i]*nx + f[V][i]*ny + f[W][i]*nz, u = f[U][i] - un*nx, v = f[V][i] - un*ny, w = f[W][i] - un*nz, s = sqrtf(u*u + v*v + w*w), k = l * l * s / r; k = k / (1 + k * (R)dt); ax[i] -= k * u; ay[i] -= k * v; az[i] -= k * w; int e = bedat(f[X][i], f[Y][i]); a[e] += u; c[e] += v; k_[e]++; }
    double w = dt / .3; w = w > 1 ? 1 : w; for (int q = 0; q < N; q++) { ub[q] += w * ((k_[q] > 0 ? a[q] / k_[q] : 0) - ub[q]); vb[q] += w * ((k_[q] > 0 ? c[q] / k_[q] : 0) - vb[q]); cnt[q] += w * ((k_[q] > 0) - cnt[q]); }
}
/* Gravel: Wong and Parker (2006) transport, pushed downhill on slopes, held back where rock shows through and under cobbles; heaps steeper than 38 degrees slide. */
static void gravel(double dt) {
    int N = gx * gy; static float *qx, *qy, *out; if (!qx) { qx = malloc(N * 4); qy = malloc(N * 4); out = malloc(N * 4); } const double sub = (ROCK - RHO) * G * S.d50, qs = sqrt((ROCK / RHO - 1) * G * S.d50 * S.d50 * S.d50), l = KAPPA / log(fmax(30 * .5 * S.dp / S.ks_gravel, 3)), pore = 1 / .65;
    memset(cover, 0, N * 4); for (int k = 0; k < m_; k++) if (c_[k][2] > -90) { double a = M_PI / 4 * cd_[k] * cd_[k]; cover[gcell(c_[k][0], c_[k][1])] += a / (9 * ge * ge); }
    #pragma omp parallel for
    for (int i = 0; i < gx; i++) for (int j = 0; j < gy; j++) { int c = i * gy + j; qx[c] = qy[c] = 0; if (grav[c] < 1e-4 || i < 2 || j < 1 || j > gy - 2) continue; int q = bedat((i + .5) * ge, (j + .5) * ge); double u = ub[q], v = vb[q], s = sqrt(u*u + v*v), t = RHO * l * l * s * cnt[q] / sub, sx = (top[i < gx - 1 ? c + gy : c] - top[c - gy]) / ((i < gx - 1 ? 2 : 1) * ge), sy = (top[c + 1] - top[c - 1]) / (2 * ge), a = t * u - S.crit / .8 * sx, d = t * v - S.crit / .8 * sy, m = sqrt(a*a + d*d), hide = 0; if (t * s < 1e-4) continue;
        for (int p = -1; p <= 1; p++) for (int w = -1; w <= 1; w++) { int e = (i + p < gx ? i + p : i) * gy + j + w; hide += cover[e]; } hide = hide > .9 ? .9 : hide; double fl = m > S.crit ? 3.97 * pow(m - S.crit, 1.5) * qs * pore * fmin(grav[c] / S.d50, 1) * (1 - hide) : 0; fl = fmin(fl, grav[c] * ge / (4 * dt)); qx[c] = fl * a / (m + 1e-12); qy[c] = fl * d / (m + 1e-12); move_[c] += fl * dt; }
    memset(out, 0, N * 4); double left = 0;
    for (int i = 0; i < gx; i++) for (int j = 0; j < gy; j++) { int c = i * gy + j; double a = fabs(qx[c]) * dt / ge, d = fabs(qy[c]) * dt / ge; if (a + d <= 0) continue; out[c] -= a + d; int e = qx[c] > 0 ? i + 1 : i - 1; if (e < gx && e >= 0) out[e * gy + j] += a; else left += a; e = qy[c] > 0 ? j + 1 : j - 1; if (e >= 0 && e < gy) out[i * gy + e] += d; else out[c] += d; }
    gone += left * ge * ge; if (S.feed > 0) { int i0 = (int)(1.5 / ge), w = 0; for (int j = 0; j < gy; j++) w += cnt[bedat((i0 + .5) * ge, (j + .5) * ge)] > .5; if (w) { double a = S.feed / ROCK * pore * dt / (w * 4 * ge * ge); for (int i = i0; i < i0 + 4; i++) for (int j = 0; j < gy; j++) if (cnt[bedat((i0 + .5) * ge, (j + .5) * ge)] > .5) out[i * gy + j] += a; came += a * w * 4 * ge * ge; } }
    #pragma omp parallel for
    for (int c = 0; c < N; c++) { grav[c] = fmaxf(grav[c] + out[c], 0); top[c] = rock[c] + grav[c]; }
    const float steep = .78 * ge; for (int i = 1; i < gx - 1; i++) for (int j = 1; j < gy - 1; j++) { int c = i * gy + j; if (grav[c] <= 0) continue; int e = c; const int a[4] = { c + 1, c - 1, c + gy, c - gy }; for (int k = 0; k < 4; k++) if (top[a[k]] < top[e]) e = a[k]; float over = top[c] - top[e] - steep; if (over > 0) { float d = fminf(over * .3f, grav[c]); grav[c] -= d; grav[e] += d; top[c] -= d; top[e] += d; } }
}

/* ---- in and out ---- */
static double surf(double x0, double x1) { double s = 0, w = 0; static double *a; if (!a) a = malloc(bx * by * 8); memset(a, 0, bx * by * 8); for (int i = 0; i < n; i++) if (f[X][i] > x0 && f[X][i] < x1) a[bedat(f[X][i], f[Y][i])] += vol[i]; for (int c = 0; c < bx * by; c++) if (a[c] > 2 * S.dp * S.dp * S.dp) { double x = (c / by + .5) * S.dp, y = (c % by + .5) * S.dp; s += ground(x, y, 0, 0, 0) + a[c] / (S.dp * S.dp); w++; } return w > 0 ? s / w : S.slot[3]; }
static double pushed, inlevel; static long in_, out_, lost, caught;
static void add(double x, double y, double z, double u, int fed) { if (n >= cap) { fprintf(stderr, "Too much water for the space set aside\n"); exit(5); } f[X][n] = x; f[Y][n] = y; f[Z][n] = z; f[U][n] = u; f[V][n] = f[W][n] = 0; f[NUT][n] = 0; f[FED][n] = fed; f[P][n] = RHO * G * fmax(inlevel - z, 0); f[D][n] = RHO + f[P][n] / cs2; vol[n] = S.dp * S.dp * S.dp; n++; }
static void slot_layer(double x, double u) { for (double y = S.slot[0] + .5 * S.dp; y < S.slot[1]; y += S.dp) for (double z = S.slot[2] + .5 * S.dp; z < S.slot[3]; z += S.dp) add(x, y, z, u, 1); }

static void save(FILE *fr, double t) {
    int32_t head_[2] = { n, m_ }; float tt = t; fwrite(&tt, 4, 1, fr); fwrite(head_, 4, 2, fr); int16_t *q = malloc((size_t)n * 8);
    for (int i = 0; i < n; i++) { q[4*i] = f[X][i] * 500; q[4*i+1] = f[Y][i] * 500; q[4*i+2] = f[Z][i] * 500; q[4*i+3] = fminf(sqrtf(f[U][i]*f[U][i] + f[V][i]*f[V][i] + f[W][i]*f[W][i]), 30) * 1000; } fwrite(q, 8, n, fr); free(q);
    for (int k = 0; k < m_; k++) { float a[3] = { c_[k][0], c_[k][1], c_[k][2] }; fwrite(a, 4, 3, fr); } int16_t *g = malloc(gx * gy * 2); for (int c = 0; c < gx * gy; c++) g[c] = grav[c] * 20000; fwrite(g, 2, gx * gy, fr); free(g); fflush(fr);
}

int main(int argc, char **argv) {
    if (argc < 5) return 2; FILE *in = fopen(argv[1], "rb"); if (!in) { perror(argv[1]); return 2; } static char text[1 << 16]; text[0] = '\n'; text[1 + fread(text + 1, 1, sizeof text - 2, in)] = 0; fclose(in);
    #define GET(k, d) S.k = num(text, #k, d)
    GET(dp, .1); GET(lx, 10); GET(ly, 5); GET(c0, 40); GET(cfl, .9); GET(alpha, .01); GET(cs, .15); GET(delta, .1); GET(even, 4); GET(end, 10); GET(frame, 1); GET(film0, 1e9); GET(film1, 1e9); GET(film, .04); GET(mean0, 1e9); GET(q, 0); GET(ramp, 3); GET(ks_rock, .03); GET(ks_gravel, .08); GET(d50, .032); GET(crit, .05); GET(feed, 0); GET(cd, 1); GET(cl, .3); GET(grip, 1.2); GET(bed0, 0); GET(base, 0); S.threads = num(text, "threads", 0); S.moving = num(text, "moving", 1);
    S.slot[0] = num(text, "slot_y0", 0); S.slot[1] = num(text, "slot_y1", 0); S.slot[2] = num(text, "slot_z0", 0); S.slot[3] = num(text, "slot_z1", 0); double tilt = num(text, "push", 0); if (S.threads) omp_set_num_threads(S.threads);
    char path[4096]; const double r = S.dp; h = 1.3 * r; cs2 = S.c0 * S.c0; skin = .4 * r;
    in = fopen(argv[2], "rb"); int32_t gg[2]; float gef; if (!in || fread(gg, 4, 2, in) != 2 || fread(&gef, 4, 1, in) != 1) return 3; gx = gg[0]; gy = gg[1]; ge = gef; const int N = gx * gy; rock = malloc(N * 4); grav = malloc(N * 4); grav0 = malloc(N * 4); top = malloc(N * 4); move_ = calloc(N, 4); cover = calloc(N, 4); float *level = malloc(N * 4);
    if (fread(rock, 4, N, in) != (size_t)N || fread(grav, 4, N, in) != (size_t)N || fread(level, 4, N, in) != (size_t)N) return 3; fclose(in); memcpy(grav0, grav, N * 4); double zmin = 1e9, zmax = -1e9; for (int c = 0; c < N; c++) { top[c] = rock[c] + grav[c]; zmin = fmin(zmin, top[c]); zmax = fmax(zmax, top[c]); }
    in = fopen(argv[3], "rb"); int32_t mm = 0; if (in && fread(&mm, 4, 1, in) == 1) { m_ = mm; float *q = malloc(m_ * 16 + 16); if (fread(q, 16, m_, in) != (size_t)m_) return 3; size_t s = (m_ + 1) * 24; c_ = calloc(1, s); cv = calloc(1, s); cw = calloc(1, s); cf = calloc(1, s); cu = calloc(1, s); c0_ = calloc(1, s); cd_ = calloc(m_ + 1, 8); cwet = calloc(m_ + 1, 8); calm = calloc(m_ + 1, 8); awake = calloc(m_ + 1, 1); next = malloc((m_ + 1) * 4); for (int k = 0; k < m_; k++) { for (int a = 0; a < 3; a++) c0_[k][a] = c_[k][a] = q[4*k+a]; cd_[k] = q[4*k+3]; calm[k] = 1; box = fmax(box, cd_[k]); } free(q); } if (in) fclose(in);
    if (m_) { hx_ = S.lx / box + 1; hy_ = S.ly / box + 1; head = malloc(hx_ * hy_ * 4); }
    lo[0] = -5 * r; lo[1] = -r; lo[2] = zmin - 5 * r; cs[0] = .6 * r; cs[1] = cs[2] = (2 * h + skin) / 2; nc[0] = (S.lx + 12 * r) / cs[0] + 1; nc[1] = (S.ly + 2 * r) / cs[1] + 1; nc[2] = (zmax + 2 - lo[2]) / cs[2] + 1; size_t cells = (size_t)nc[0] * nc[1] * nc[2]; start = malloc((cells + 3) * 4); bstart = malloc((cells + 3) * 4);
    /* water at the start: up to the given level, evenly packed */
    int count = 0; for (int pass = 0; pass < 2; pass++) { if (pass) { cap = count * 1.3 + num(text, "room", 60) / (r * r * r) + 1000; for (int k = 0; k < FIELDS; k++) { f[k] = calloc(cap + 16, 4); o_[k] = calloc(cap + 16, 4); } R **more[] = { &ax, &ay, &az, &dd, &full, &vol, &hx, &hy, &hz }; for (int k = 0; k < 9; k++) *more[k] = calloc(cap + 16, 4); cell = malloc((size_t)(cap > capb ? cap : capb) * 4); nf = malloc(cap * 4); nw = malloc(cap * 4); lf = malloc((size_t)cap * sizeof *lf); lw = malloc((size_t)cap * sizeof *lw); }
        for (int i = 0; i < (int)(S.lx / r); i++) for (int j = 0; j < (int)(S.ly / r); j++) { double x = (i + .5) * r, y = (j + .5) * r, g = ground(x, y, 0, 0, 0), l = level[gcell(x, y)]; for (double z = g + .5 * r; z < l; z += r) { if (pass) { inlevel = l; add(x, y, z, 0, 0); } else count++; } } }
    bx = ceil(S.lx / r); by = ceil(S.ly / r); const double area = (S.slot[1] - S.slot[0]) * (S.slot[3] - S.slot[2]); const int feeding = S.q > 0 && area > 0; if (feeding) { inlevel = surf(.3, 1.5); for (int k = 0; k < 4; k++) slot_layer(-(k + .5) * r, 0); }
    const size_t B = bx * by; ub = calloc(B, 8); vb = calloc(B, 8); cnt = calloc(B, 8); double *md = calloc(B, 8), *mu = calloc(B, 8), *mv = calloc(B, 8), *mt = calloc(B, 8), *ms = calloc(B, 8), meant = 0;
    snprintf(path, 4096, "%s.frames", argv[4]); FILE *fr = fopen(path, "wb"); snprintf(path, 4096, "%s.log", argv[4]); FILE *lg = fopen(path, "w"); if (!fr || !lg) return 3; { int32_t a[3] = { gx, gy, m_ }; fwrite(a, 4, 3, fr); for (int k = 0; k < m_; k++) { float d = cd_[k]; fwrite(&d, 4, 1, fr); } } fprintf(lg, "# t inflow outflow water inlevel umax gravel moved cobbles_moved gone\n");
    walls(); double t = 0, moved = 1e9, nextf = 0, nextl = 0, nextw = .25, clock_ = omp_get_wtime(); long step = 0; double umax = 0, outq = 0, inq = 0; long out0 = 0, in0 = 0; double tl0 = 0; printf("%d water grains, %d rock grains, %d cobbles\n", n, nb, m_); fflush(stdout);
    while (t < S.end - 1e-9) {
        if (feeding && pushed >= r) { pushed -= r; slot_layer(-3.5 * r + pushed, S.q / area * fmin(t / S.ramp, 1)); in_ += lround(area / (r * r)); moved = 1e9; }
        if (S.moving && t >= S.bed0 && t >= nextw) { walls(); nextw = t + .25; moved = 1e9; }
        if (moved > .5 * skin) { int k = 0; for (int i = 0; i < n; i++) { int off = f[X][i] > S.lx + r; int bad = !(f[X][i] > -5 * r && f[Y][i] > 0 && f[Y][i] < S.ly && f[Z][i] > zmin - 2 * r && f[Z][i] < zmax + 4); if (off || bad) { out_ += off; lost += !off; continue; } if (k != i) { for (int q = 0; q < FIELDS; q++) f[q][k] = f[q][i]; vol[k] = vol[i]; } k++; } n = k;
            bin(n, f, FIELDS, o_, start); for (int q = 0; q < FIELDS; q++) { R *s = f[q]; f[q] = o_[q]; o_[q] = s; }
            #pragma omp parallel for
            for (int i = 0; i < n; i++) vol[i] = RHO * r * r * r / f[D][i];
            lists(); moved = 0; }
        static int based; if (!based && t >= S.base) { based = 1; for (int k = 0; k < m_; k++) memcpy(c0_[k], c_[k], 24); memcpy(grav0, grav, N * 4); memset(move_, 0, N * 4); }       /* stones and gravel have found their places: count from here */
        if (t >= nextf) { save(fr, t); nextf = t >= S.film0 && t < S.film1 ? t + S.film : t < S.film0 ? fmin(t + S.frame, S.film0) : t + S.frame; }
        forces(); double a2 = 0; umax = 0;
        #pragma omp parallel for reduction(max:umax, a2)
        for (int i = 0; i < n; i++) { umax = fmax(umax, f[U][i]*f[U][i] + f[V][i]*f[V][i] + f[W][i]*f[W][i]); a2 = fmax(a2, ax[i]*ax[i] + ay[i]*ay[i] + az[i]*az[i]); } umax = sqrt(umax);
        if (!(umax < S.c0)) { fprintf(stderr, "The water ran away at t = %g s\n", t); return 4; }
        double dt = fmin(S.cfl * h / (S.c0 + umax), .3 * sqrt(h / sqrt(a2 + 1e-9))); dt = fmin(dt, S.end - t + 1e-9); if (feeding) inlevel += fmin(dt / .5, 1) * (step % 20 == 0 ? 20 * (surf(.3, 1.5) - inlevel) : 0) * .5;
        bottom(dt); if (m_) { soak(dt); if (S.moving && t >= S.bed0) stones(dt); }
        const double uin = feeding ? S.q / area * fmin(t / S.ramp, 1) : 0; long c1 = 0;
        #pragma omp parallel for
        for (int i = 0; i < n; i++) { if (f[FED][i] > .5f) { f[U][i] = uin; f[V][i] = f[W][i] = 0; hx[i] = hy[i] = hz[i] = 0; } else { f[U][i] += (ax[i] + (R)tilt) * dt; f[V][i] += ay[i] * dt; f[W][i] += az[i] * dt; } }
        density(); double um = 0;
        #pragma omp parallel for reduction(+:c1) reduction(max:um)
        for (int i = 0; i < n; i++) { if (f[FED][i] > .5f) { f[X][i] += uin * dt; f[P][i] = RHO * G * fmaxf(inlevel - f[Z][i], 0); f[D][i] = RHO + f[P][i] / cs2; if (f[X][i] > 0) f[FED][i] = 0; vol[i] = r * r * r; continue; }
            f[D][i] += dd[i] * dt; if (f[D][i] < RHO) f[D][i] = RHO; if (f[D][i] > 1.2f * RHO) f[D][i] = 1.2f * RHO; f[P][i] = cs2 * (f[D][i] - RHO); vol[i] = RHO * r * r * r / f[D][i];
            f[X][i] += (f[U][i] + hx[i]) * dt; f[Y][i] += (f[V][i] + hy[i]) * dt; f[Z][i] += (f[W][i] + hz[i]) * dt; if (f[X][i] < 0) { const int hole = f[Y][i] > S.slot[0] && f[Y][i] < S.slot[1] && f[Z][i] > S.slot[2] && f[Z][i] < S.slot[3]; if (!hole || f[X][i] < 0) { f[X][i] = .05f * r; f[U][i] = fmaxf(f[U][i], 0); } }
            R nx, ny, nz, g = ground(f[X][i], f[Y][i], &nx, &ny, &nz), d = (f[Z][i] - g) * nz; if (d < .1f * r) { R k = fminf(.1f * r - d, .5f * r); f[X][i] += k * nx; f[Y][i] += k * ny; f[Z][i] += k * nz; R un = f[U][i]*nx + f[V][i]*ny + f[W][i]*nz; if (un < 0) { f[U][i] -= un*nx; f[V][i] -= un*ny; f[W][i] -= un*nz; } c1++; } R s = f[U][i]*f[U][i] + f[V][i]*f[V][i] + f[W][i]*f[W][i]; um = fmax(um, s); }
        caught += c1; pushed += uin * dt; moved += (sqrt(um) * 1.0 + .05) * dt; t += dt; step++;
        static double bank; bank += dt; if (step % 5 == 0) { if (S.moving && t >= S.bed0) gravel(bank); bank = 0;
            if (t >= S.mean0) { static double *a, *u, *v, *k; if (!a) { a = malloc(B * 8); u = malloc(B * 8); v = malloc(B * 8); k = malloc(B * 8); } memset(a, 0, B * 8); memset(u, 0, B * 8); memset(v, 0, B * 8); memset(k, 0, B * 8);
                for (int i = 0; i < n; i++) { if (f[X][i] < 0) continue; int c = bedat(f[X][i], f[Y][i]); a[c] += vol[i]; u[c] += vol[i] * f[U][i]; v[c] += vol[i] * f[V][i]; k[c] += vol[i] * sqrtf(f[U][i]*f[U][i] + f[V][i]*f[V][i] + f[W][i]*f[W][i]); } meant++; const double l = KAPPA / log(fmax(30 * .5 * r / S.ks_gravel, 3)); for (size_t c = 0; c < B; c++) { md[c] += a[c]; mu[c] += u[c]; mv[c] += v[c]; ms[c] += k[c]; mt[c] += RHO * l * l * (ub[c] * ub[c] + vb[c] * vb[c]) * cnt[c]; } } }
        if (t >= nextl) { double span = t - tl0; if (span > 0) { outq = (out_ - out0) * r * r * r / span; inq = (in_ - in0) * r * r * r / span; } out0 = out_; in0 = in_; tl0 = t; double g = 0, a = 0; int away = 0; for (int c = 0; c < N; c++) { g += grav[c]; a += fabs(grav[c] - grav0[c]); } for (int k = 0; k < m_; k++) { double q = hypot(c_[k][0] - c0_[k][0], c_[k][1] - c0_[k][1]); away += q > cd_[k]; } double w = 0; for (int i = 0; i < n; i++) if (f[FED][i] < .5f) w += vol[i];
            fprintf(lg, "%.3f %.4f %.4f %.4f %.4f %.3f %.5f %.5f %d %.5f\n", t, inq, outq, w, inlevel, umax, g * ge * ge, a * ge * ge / 2, away, gone); fflush(lg); nextl = floor(t + 1 + 1e-6); }
        if (step % 2000 == 0) { printf("t = %.1f s, %ld steps, %.0f s, %d grains, fastest %.1f m/s, in %.2f out %.2f m3/s\n", t, step, omp_get_wtime() - clock_, n, umax, inq, outq); fflush(stdout); } }
    save(fr, t); fclose(fr); fclose(lg); snprintf(path, 4096, "%s.end", argv[4]); FILE *en = fopen(path, "wb"); int32_t a[2] = { bx, by }; fwrite(a, 4, 2, en); double *maps[] = { md, mu, mv, ms, mt }; for (int k = 0; k < 5; k++) for (size_t c = 0; c < B; c++) { float q = meant > 0 ? (k == 4 ? mt[c] / meant : k == 0 ? md[c] / meant / (r * r) : maps[k][c] / fmax(md[c], 1e-12)) : 0; fwrite(&q, 4, 1, en); } fwrite(grav, 4, N, en); fwrite(move_, 4, N, en); fclose(en);
    printf("done %ld steps %.1f s; %ld times a grain was put back out of the rock, %ld lost\n", step, omp_get_wtime() - clock_, caught, lost); return 0;
}
