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
#define G 9.81f
#define RHO 1000.f
#define KAPPA 0.41f
#define NG 2
#define MAXT 64
typedef float R;

static struct { double dp, xa, xb, half, chalf, xl, floor, top, c0, alpha, cs, delta, cfl, end, frame, log, ks, thick, level[3], conc[3][2],
    ws[2], d50, tau_dep, tau_fresh, tau_native, m_fresh, m_native, dens_mud, dens_sand, slab, ramp; int threads; } S;
static int kind[NG], nop[NG], nhold; static double op[NG][MAXT][2], hold[MAXT][2], gx[NG];

static double num(const char *t, const char *k, double d) { char key[64]; snprintf(key, 64, "\n%s ", k); const char *p = strstr(t, key); return p ? atof(p + strlen(key)) : d; }
static int list(const char *t, const char *k, double *v, int n) { char key[64]; snprintf(key, 64, "\n%s ", k); const char *p = strstr(t, key); int c = 0; if (!p) return 0; p += strlen(key);
    while (c < n) { char *e; double q = strtod(p, &e); if (e == p) break; v[c++] = q; p = e; while (*p == ' ') p++; if (*p == '\n') break; } return c; }
static double table(double (*a)[2], int n, double t) { if (n < 1) return 0; if (t <= a[0][0]) return a[0][1]; for (int i = 1; i < n; i++) if (t < a[i][0]) return a[i-1][1] + (a[i][1] - a[i-1][1]) * (t - a[i-1][0]) / (a[i][0] - a[i-1][0]); return a[n-1][1]; }

/* ---- particles ---- */
#define FIELDS 13
enum { X, Y, Z, U, V, W, D, P, M, VOL, NUT, MUD, SAND };
static int n, cap; static R *f[FIELDS], *g_[FIELDS], *room, *mu, *cm, *csa, *ax, *ay, *az, *dd, *s2, *q1, *q2; static int *cell;
static int nb; static R *b[8], *bs[8]; enum { BX, BY, BZ, BU, BV, BW, BVOL, BK };            /* walls: position, speed, volume, on or off */
static int nbx; static R *home[3]; static signed char *part;                                 /* part: 0 wall, 1 floor, 2.. gate, 10 11 pistons */
static R h, cs2, lo[3]; static int nc[3]; static int *start, *bstart; static double csize;
/* ---- bed map ---- */
static int bx, by; static double *zb, *zb0, (*fresh)[2], (*native)[2], *tau, *ub, *vb, *cnt, (*cb)[2]; static char *wetbed; static double shear0; static int *bcell;

static inline int bedat(R x, R y) { int i = (int)((x - S.xa) / S.dp), j = (int)(y / S.dp); i = i < 0 ? 0 : i >= bx ? bx - 1 : i; j = j < 0 ? 0 : j >= by ? by - 1 : j; return i * by + j; }
static int inside(double x, double y) { return y > 0 && y < (fabs(x) < S.xl ? S.chalf : S.half); }

static void bin(int count, R **a, int nf, R **o, int *st) {
    int N = nc[0] * nc[1] * nc[2]; memset(st, 0, (N + 2) * sizeof(int));
    #pragma omp parallel for
    for (int i = 0; i < count; i++) { int c[3]; for (int k = 0; k < 3; k++) { c[k] = (int)((a[k][i] - lo[k]) / csize); c[k] = c[k] < 1 ? 1 : c[k] > nc[k] - 2 ? nc[k] - 2 : c[k]; } cell[i] = (c[1] * nc[2] + c[2]) * nc[0] + c[0]; }
    for (int i = 0; i < count; i++) st[cell[i] + 2]++;
    for (int c = 0; c < N; c++) st[c + 2] += st[c + 1];
    static int *to; static int toc; if (toc < count) { to = realloc(to, count * sizeof(int)); toc = count; }
    for (int i = 0; i < count; i++) to[i] = st[cell[i] + 1]++;
    #pragma omp parallel for
    for (int k = 0; k < nf; k++) for (int i = 0; i < count; i++) o[k][to[i]] = a[k][i];
}

static double wallpos[2], wallv[2], gatev[NG], gateo[NG];
/* Put the moving walls where the timetable has them, the floor on the bed, and sort them. */
static void walls(void) {
    double r = S.dp;
    #pragma omp parallel for
    for (int i = 0; i < nbx; i++) {
        double x = home[0][i], y = home[1][i], z = home[2][i], u = 0, v = 0, w = 0; int p = part[i];
        if (p == 1) { z += zb[bedat(x, y)]; }
        else if (p >= 10) { x += wallpos[p - 10]; u = wallv[p - 10]; }
        else if (p >= 2) { int g = p - 2; double o = gateo[g];
            if (kind[g] == 0) { y += o * S.chalf; v = gatev[g] * S.chalf; }
            else { double rise = S.top - S.floor; z += o * rise; w = gatev[g] * rise; }
        }
        bs[BX][i] = x; bs[BY][i] = y; bs[BZ][i] = z; bs[BU][i] = u; bs[BV][i] = v; bs[BW][i] = w; bs[BVOL][i] = r * r * r; bs[BK][i] = p;
    }
    bin(nbx, bs, 8, b, bstart); nb = nbx;
}

/* A grain that slips into solid ground is put back at the nearest face, moving with that face. Counts how often. */
static long caught; static double xh;
static inline int back(int i) {
    double x = f[X][i], y = f[Y][i], z = f[Z][i], eps = .15 * S.dp; int hit = 0;
    for (int g = 0; g < NG; g++) { double a = fabs(x - gx[g]), in = xh - a; if (in <= 0 || y > S.chalf) continue; double o = gateo[g], edge = 0, ve = 0, gap; int up = 0;
        if (kind[g] == 0) { edge = o * S.chalf; ve = gatev[g] * S.chalf; gap = y - edge; }
        else { edge = S.floor + o * (S.top - S.floor); ve = gatev[g] * (S.top - S.floor); gap = z - edge; up = 1; }
        if (gap <= 0) continue; hit = 1;
        if (gap < in) { if (up) { z = edge - eps; if (f[W][i] > ve) f[W][i] = ve; } else { y = edge - eps; if (f[V][i] > ve) f[V][i] = ve; } }
        else { x = gx[g] + (x > gx[g] ? 1 : -1) * (xh + eps); f[U][i] = 0; } }
    if (y > S.half) { y = S.half - eps; f[V][i] = fmin(f[V][i], 0); hit = 1; }
    if (fabs(x) < S.xl && y > S.chalf) { hit = 1; if (y - S.chalf < S.xl - fabs(x)) { y = S.chalf - eps; f[V][i] = fmin(f[V][i], 0); } else { x = (x > 0 ? 1 : -1) * (S.xl + eps); f[U][i] = 0; } }
    if (x < S.xa + wallpos[0]) { x = S.xa + wallpos[0] + eps; f[U][i] = wallv[0]; hit = 1; } if (x > S.xb + wallpos[1]) { x = S.xb + wallpos[1] - eps; f[U][i] = wallv[1]; hit = 1; }
    if (y < 0) { y = -y; f[V][i] = -f[V][i]; }
    f[X][i] = x; f[Y][i] = y; f[Z][i] = z; return hit;
}

#define NEAR(K) const R rx = xi - x_[j], ry = yi - y_[j], rz = zi - z_[j], r2 = rx*rx + ry*ry + rz*rz, q = sqrtf(r2) * hinv, t = 1.f - .5f * q, F = r2 < rc2 ? K * t * t * t : 0.f
#define ROWS for (int cy = -1; cy <= 1; cy++) for (int cz = -1; cz <= 1; cz++)

static void forces(void) {
    const R hinv = 1.f / h, rc2 = 4 * h * h, kf = -5.f * 21.f / (16.f * M_PI * h*h*h) / (h * h), eta = .01f * h * h, rg = RHO * G;
    #pragma omp parallel for collapse(2) schedule(dynamic, 1)
    for (int jy = 1; jy < nc[1] - 1; jy++) for (int jz = 1; jz < nc[2] - 1; jz++) for (int jx = 1; jx < nc[0] - 1; jx++) {
        int c = (jy * nc[2] + jz) * nc[0] + jx; if (start[c] == start[c + 1]) continue;
        for (int i = start[c]; i < start[c + 1]; i++) {
            const R xi = f[X][i], yi = f[Y][i], zi = f[Z][i], ui = f[U][i], vi = f[V][i], wi = f[W][i], pi = f[P][i], mi = mu[i], ri = 1.f / f[D][i]; R fx = 0, fy = 0, fz = 0, ss = 0;
            ROWS { int k = c + (cy * nc[2] + cz) * nc[0]; int a = start[k - 1], e = start[k + 2];
                const R *restrict x_ = f[X], *restrict y_ = f[Y], *restrict z_ = f[Z], *restrict u_ = f[U], *restrict v_ = f[V], *restrict w_ = f[W], *restrict p_ = f[P], *restrict o_ = room, *restrict n_ = mu;
                #pragma omp simd reduction(+:fx,fy,fz,ss)
                for (int j = a; j < e; j++) { NEAR(kf); const R du = ui - u_[j], dv = vi - v_[j], dw = wi - w_[j], vf = o_[j] * F, pr = -vf * (pi + p_[j]), k2 = vf * r2 / (r2 + eta), vs = (mi + n_[j]) * k2;
                    fx += pr * rx + vs * du; fy += pr * ry + vs * dv; fz += pr * rz + vs * dw; ss -= k2 * (du*du + dv*dv + dw*dw); }
                a = bstart[k - 1]; e = bstart[k + 2]; if (a < e) { const R *restrict x_ = b[BX], *restrict y_ = b[BY], *restrict z_ = b[BZ], *restrict o_ = b[BVOL];
                #pragma omp simd reduction(+:fx,fy,fz)
                for (int j = a; j < e; j++) { NEAR(kf); R pw = pi + rg * rz; pw = pw > 0 ? pw : 0; const R pr = -o_[j] * (pi + pw) * F; fx += pr * rx; fy += pr * ry; fz += pr * rz; } } }
            ax[i] = fx * ri; ay[i] = fy * ri; az[i] = fz * ri - G; s2[i] = ss > 0 ? ss : 0;
        } }
}

static void density(double dt) {
    const R hinv = 1.f / h, rc2 = 4 * h * h, kf = -5.f * 21.f / (16.f * M_PI * h*h*h) / (h * h), eta = .01f * h * h, dc = 2 * S.delta * h * S.c0, hy = RHO * G / cs2, w1 = S.ws[0], w2 = S.ws[1];
    #pragma omp parallel for collapse(2) schedule(dynamic, 1)
    for (int jy = 1; jy < nc[1] - 1; jy++) for (int jz = 1; jz < nc[2] - 1; jz++) for (int jx = 1; jx < nc[0] - 1; jx++) {
        int c = (jy * nc[2] + jz) * nc[0] + jx; if (start[c] == start[c + 1]) continue;
        for (int i = start[c]; i < start[c + 1]; i++) {
            const R xi = f[X][i], yi = f[Y][i], zi = f[Z][i], ui = f[U][i], vi = f[V][i], wi = f[W][i], di = f[D][i], c1 = cm[i], c2 = csa[i], ki = mu[i]; R r = 0, dif = 0, e1 = 0, e2 = 0;
            ROWS { int k = c + (cy * nc[2] + cz) * nc[0]; int a = start[k - 1], e = start[k + 2];
                const R *restrict x_ = f[X], *restrict y_ = f[Y], *restrict z_ = f[Z], *restrict u_ = f[U], *restrict v_ = f[V], *restrict w_ = f[W], *restrict d_ = f[D], *restrict o_ = room, *restrict n_ = mu, *restrict a_ = cm, *restrict b_ = csa;
                #pragma omp simd reduction(+:r,dif,e1,e2)
                for (int j = a; j < e; j++) { NEAR(kf); const R vf = o_[j] * F; r += vf * ((ui - u_[j]) * rx + (vi - v_[j]) * ry + (wi - w_[j]) * rz); dif -= vf * ((d_[j] - di) - hy * rz);
                    const R d1 = a_[j], d2 = b_[j], kd = vf * (ki + n_[j]) * r2 / (r2 + eta), fall = 2 * vf * rz;                          /* fall < 0 for a higher particle i */
                    e1 += kd * (c1 - d1) + fall * w1 * (rz > 0 ? c1 : d1); e2 += kd * (c2 - d2) + fall * w2 * (rz > 0 ? c2 : d2); }
                a = bstart[k - 1]; e = bstart[k + 2]; if (a < e) { const R *restrict x_ = b[BX], *restrict y_ = b[BY], *restrict z_ = b[BZ], *restrict u_ = b[BU], *restrict v_ = b[BV], *restrict w_ = b[BW], *restrict o_ = b[BVOL];
                #pragma omp simd reduction(+:r)
                for (int j = a; j < e; j++) { NEAR(kf); r += o_[j] * F * ((ui - u_[j]) * rx + (vi - v_[j]) * ry + (wi - w_[j]) * rz); } } }
            dd[i] = di * r + dc * dif; q1[i] = e1; q2[i] = e2;
        } }
}

/* ---- bed: shear, erosion, settling, bed load ---- */
static double ledger[6];                                                       /* 0 1 eroded, 2 3 settled, 4 5 rolled out of the map */
static void bedstep(double dt, double t) {
    int N = bx * by; double near = 1.3 * S.dp, z0 = S.ks / 30, w = fmin(dt / .3, 1), dg = 1.65 * 9.81 * S.d50, star = S.d50 * pow(1.65 * 9.81 / 1e-12, 1. / 3), crit = (star < 4 ? .24 / star : star < 10 ? .14 * pow(star, -.64) : .04 * pow(star, -.1)) * dg * RHO;
    memset(cnt, 0, N * sizeof(double)); memset(cb, 0, 2 * N * sizeof(double)); static double *su, *sv, *sz; if (!su) { su = malloc(N * 8); sv = malloc(N * 8); sz = malloc(N * 8); } memset(su, 0, N * 8); memset(sv, 0, N * 8); memset(sz, 0, N * 8);
    #pragma omp parallel for
    for (int i = 0; i < n; i++) { int c = bedat(f[X][i], f[Y][i]); bcell[i] = f[Z][i] - zb[c] < near ? c : -1; }
    for (int i = 0; i < n; i++) { int c = bcell[i]; if (c < 0) continue; double v = f[VOL][i]; cnt[c] += v; su[c] += v * f[U][i]; sv[c] += v * f[V][i]; sz[c] += v * fmax(f[Z][i] - zb[c], .2 * S.dp); cb[c][0] += f[MUD][i]; cb[c][1] += f[SAND][i]; }
    static double (*gain)[2]; if (!gain) gain = malloc(N * 16); double er[2] = {0, 0}, se[2] = {0, 0}, A = S.dp * S.dp;
    #pragma omp parallel for reduction(+:er[:2], se[:2])
    for (int c = 0; c < N; c++) { gain[c][0] = gain[c][1] = 1e30; tau[c] = 0; if (!wetbed[c] || cnt[c] <= 0) { continue; }
        double u = su[c] / cnt[c], v = sv[c] / cnt[c]; ub[c] += w * (u - ub[c]); vb[c] += w * (v - vb[c]); double hgt = sz[c] / cnt[c], sp = hypot(ub[c], vb[c]), us = KAPPA * sp / log(fmax(hgt / z0, 3)); tau[c] = RHO * us * us; if (t < S.ramp) { gain[c][0] = cb[c][0]; gain[c][1] = cb[c][1]; continue; }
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

/* Still water for a while: mud and sand sink straight down, column by column. */
static void rest(double T) {
    int nz = (int)((S.top - S.floor + 6) / S.dp) + 2, bh = (by + 1) / 2, N = ((bx + 1) / 2) * bh; double *m = calloc((size_t)N * nz * 2, 8), *v = calloc((size_t)N * nz, 8), A = S.dp * S.dp;      /* columns two cells square, so that few are empty */
    #define AT(c, k) ((size_t)(c) * nz + (k))
    int *lay = malloc(n * sizeof(int)); for (int i = 0; i < n; i++) { int c = bedat(f[X][i], f[Y][i]), k = (int)((f[Z][i] - zb[c]) / S.dp); k = k < 0 ? 0 : k >= nz ? nz - 1 : k; c = (c / by / 2) * bh + (c % by) / 2; bcell[i] = c; lay[i] = k; v[AT(c, k)] += f[VOL][i]; m[2 * AT(c, k)] += f[MUD][i]; m[2 * AT(c, k) + 1] += f[SAND][i]; }
    for (int c = 0; c < N; c++) for (int s = 0; s < 2; s++) { double sink = S.ws[s] * T / S.dp; int w = (int)sink; double fr = sink - w, down = 0; double *q = calloc(nz, 8);
            for (int k = 0; k < nz; k++) { double a = m[2 * AT(c, k) + s]; if (a <= 0) continue; for (int e = 0; e < 2; e++) { int to = k - w - e; double part = a * (e ? fr : 1 - fr); if (to < 0) { down += part; continue; } while (to < k && v[AT(c, to)] <= 0) to++; q[to] += part; } }
            for (int k = 0; k < nz; k++) m[2 * AT(c, k) + s] = q[k]; int mine[4], wn = 0; for (int e = 0; e < 4; e++) { int i = (c / bh) * 2 + e / 2, j = (c % bh) * 2 + e % 2; if (i < bx && j < by && wetbed[i * by + j]) mine[wn++] = i * by + j; }
            for (int e = 0; e < wn; e++) fresh[mine[e]][s] += down / wn / A; ledger[2 + s] += down; free(q); }
    for (int i = 0; i < n; i++) { size_t a = AT(bcell[i], lay[i]); f[MUD][i] = m[2 * a] * f[VOL][i] / v[a]; f[SAND][i] = m[2 * a + 1] * f[VOL][i] / v[a]; }
    free(m); free(v); free(lay); heights();
}

static double level_near(double x0, double x1) {                               /* mean surface height from the water volume standing over a strip */
    double vol = 0, ground = 0, area = 0; int m = lround((x1 - x0) / S.dp); double w = (x1 - x0) / m;                /* the ends move, so go by place, not by map cell */
    for (int i = 0; i < m; i++) for (int j = 0; j < by; j++) { double x = x0 + (i + .5) * w, y = (j + .5) * S.dp; if (inside(x, y)) { ground += zb[bedat(x, y)] * w * S.dp; area += w * S.dp; } }
    #pragma omp parallel for reduction(+:vol)
    for (int i = 0; i < n; i++) if (f[X][i] > x0 && f[X][i] < x1) vol += f[M][i] / f[D][i];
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
    if (argc < 4) return 2; FILE *in = fopen(argv[1], "r"); if (!in) return 2; static char text[65536]; text[0] = '\n'; size_t got = fread(text + 1, 1, sizeof text - 2, in); text[got + 1] = 0; fclose(in);
    #define GET(k, d) S.k = num(text, #k, d)
    GET(dp, .25); GET(xa, -50); GET(xb, 50); GET(half, 10); GET(chalf, 5); GET(xl, 21); GET(floor, -4); GET(top, 1.5); GET(c0, 40); GET(alpha, .01); GET(cs, .15); GET(delta, .1); GET(cfl, .45); GET(end, 90); GET(frame, 1); GET(log, .5); GET(ks, .003); GET(thick, 1); GET(d50, 1.5e-4);
    GET(tau_dep, .1); GET(tau_fresh, .15); GET(tau_native, .5); GET(m_fresh, 5e-4); GET(m_native, 2e-4); GET(dens_mud, 400); GET(dens_sand, 1600); GET(slab, .5); GET(ramp, 4); S.threads = num(text, "threads", 0); if (S.threads) omp_set_num_threads(S.threads);
    list(text, "level", S.level, 3); list(text, "conc", &S.conc[0][0], 6); if (list(text, "ws", S.ws, 2) < 2) { S.ws[0] = 5e-4; S.ws[1] = .015; } for (int g = 0; g < NG; g++) { char k[16]; double kx[2]; snprintf(k, 16, "gate%d", g); list(text, k, kx, 2); gx[g] = kx[0]; kind[g] = kx[1]; snprintf(k, 16, "opening%d", g); nop[g] = list(text, k, &op[g][0][0], 2 * MAXT) / 2; } nhold = list(text, "hold", &hold[0][0], 2 * MAXT) / 2;
    double r = S.dp; h = 1.3 * r; cs2 = S.c0 * S.c0; csize = 2.02 * h; xh = S.thick / 2; shear0 = 0; bx = lround((S.xb - S.xa) / r); by = lround(S.half / r); int N = bx * by;
    zb = calloc(N, 8); zb0 = calloc(N, 8); base = calloc(N, 8); fresh = calloc(N, 16); native = calloc(N, 16); tau = calloc(N, 8); ub = calloc(N, 8); vb = calloc(N, 8); cnt = calloc(N, 8); cb = calloc(N, 16); wetbed = calloc(N, 1);
    in = fopen(argv[2], "rb"); if (!in || fread(base, 8, N, in) != (size_t)N || fread(fresh, 16, N, in) != (size_t)N || fread(native, 16, N, in) != (size_t)N) { fprintf(stderr, "cannot read the bed\n"); return 2; } fclose(in);
    for (int c = 0; c < N; c++) wetbed[c] = inside(S.xa + (c / by + .5) * r, (c % by + .5) * r); heights(); memcpy(zb0, zb, N * 8);

    /* water, stacked on the bed up to each pool's level */
    for (int turn = 0; turn < 2; turn++) { n = 0; for (int c = 0; c < N; c++) { if (!wetbed[c]) continue; double x = S.xa + (c / by + .5) * r, y = (c % by + .5) * r; int pool = x < gx[0] ? 0 : x < gx[1] ? 1 : 2; int shut = 0; for (int g = 0; g < NG; g++) if (fabs(x - gx[g]) < S.thick / 2 - 1e-6 && table(op[g], nop[g], 0) <= 0) shut = 1; if (shut) continue;
            double lev = S.level[pool]; int k = lround((lev - zb[c]) / r); if (k < 1) continue; double s = (lev - zb[c]) / k; for (int q = 0; q < k; q++, n++) if (turn) { double z = zb[c] + (q + .5) * s; f[X][n] = x; f[Y][n] = y; f[Z][n] = z; f[D][n] = RHO * (1 + G * (lev - z) / cs2); f[VOL][n] = r * r * s; f[M][n] = f[D][n] * r * r * s; for (int m = 0; m < 2; m++) f[MUD + m][n] = S.conc[pool][m] * r * r * s; } }
        if (!turn) { cap = n + 16; for (int k = 0; k < FIELDS; k++) { f[k] = aligned_alloc(64, (cap * 4 + 63) / 64 * 64); g_[k] = aligned_alloc(64, (cap * 4 + 63) / 64 * 64); memset(f[k], 0, cap * 4); } room = calloc(cap, 4); mu = calloc(cap, 4); cm = calloc(cap, 4); csa = calloc(cap, 4); ax = calloc(cap, 4); ay = calloc(cap, 4); az = calloc(cap, 4); dd = calloc(cap, 4); s2 = calloc(cap, 4); q1 = calloc(cap, 4); q2 = calloc(cap, 4); bcell = calloc(cap, 4); } }

    /* walls: every grid cell in solid ground that touches the water space, the floor, gates and pistons */
    int L = 3, zn = lround((S.top - S.floor) / r) + 6; for (int turn = 0; turn < 2; turn++) { nbx = 0;
        #define ADD(a, b1, c1, p1) { if (turn) { home[0][nbx] = a; home[1][nbx] = b1; home[2][nbx] = c1; part[nbx] = p1; } nbx++; }
        int more = lround(8 / r); for (int i = -more; i < bx + more; i++) for (int j = -L; j < by + L; j++) { double x = S.xa + (i + .5) * r, y = (j + .5) * r; int wet = inside(x, y), touch = 0;     /* the canal runs on 8 m for the moving ends */
            if (!wet) for (int a = -L; a <= L && !touch; a++) for (int e = -L; e <= L; e++) if (inside(x + a * r, y + e * r)) { touch = 1; break; }
            if (wet) for (int k = 0; k < L; k++) ADD(x, y, -(k + .5) * r, 1)
            else if (touch) for (int k = -L - 8, slot = y > 0 && ((!kind[0] && fabs(x - gx[0]) < xh - 1e-6) || (!kind[1] && fabs(x - gx[1]) < xh - 1e-6)); k < (slot ? 0 : zn); k++) ADD(x, y, S.floor + (k + .5) * r, 0) }
        for (int g = 0; g < NG; g++) { int ny = lround(S.chalf / r) * (kind[g] ? 1 : 2) + (kind[g] ? 0 : L);      /* a sector leaf is long enough to fill its own slot in the wall */
            for (int i = 0; i < bx; i++) { double x = S.xa + (i + .5) * r; if (fabs(x - gx[g]) < S.thick / 2 - 1e-6) for (int j = 0; j < ny; j++) for (int k = 0; k < zn; k++) ADD(x, (j + .5) * r, S.floor + (k + .5) * r, 2 + g) } }
        for (int e = 0; e < 2; e++) for (int i = 0; i < L; i++) for (int j = 0; j < by; j++) for (int k = -8; k < zn; k++) ADD(e ? S.xb + (i + .5) * r : S.xa - (i + .5) * r, (j + .5) * r, S.floor + (k + .5) * r, 10 + e)
        if (!turn) { for (int k = 0; k < 3; k++) home[k] = calloc(nbx, 4); part = calloc(nbx, 1); for (int k = 0; k < 8; k++) { b[k] = aligned_alloc(64, (nbx * 4 + 63) / 64 * 64); bs[k] = aligned_alloc(64, (nbx * 4 + 63) / 64 * 64); } } }
    cell = malloc((n > nbx ? n : nbx) * sizeof(int)); lo[0] = S.xa - 9 - csize; lo[1] = -3 * csize; lo[2] = S.floor - 4 * csize; nc[0] = (S.xb - S.xa + 18) / csize + 4; nc[1] = S.half / csize + 7; nc[2] = (S.top - S.floor + 6) / csize + 6; start = calloc((size_t)nc[0] * nc[1] * nc[2] + 3, 4); bstart = calloc((size_t)nc[0] * nc[1] * nc[2] + 3, 4);
    printf("%d water particles, %d wall particles\n", n, nbx); fflush(stdout); walls(); bin(n, f, FIELDS, g_, start); for (int k = 0; k < FIELDS; k++) { R *q = f[k]; f[k] = g_[k]; g_[k] = q; }

    char name[1024]; snprintf(name, 1024, "%s.frames", argv[3]); FILE *fr = fopen(name, "wb"); snprintf(name, 1024, "%s.log", argv[3]); FILE *lg = fopen(name, "w"); if (!fr || !lg) return 2; int hd[4] = { bx, by, n, 0 }; fwrite(hd, 4, 4, fr);
    fprintf(lg, "# t gate0 gate1 low chamber high flow0 flow1 mudwater sandwater mudeaten sandeaten mudset sandset umax\n"); double t = 0, nextf = 0, nextl = 0, umax = 0, begin = omp_get_wtime(), vol0[2] = {0, 0}, vt = 0, nextb = 0; long step = 0; int hi = 0;
    while (t < S.end - 1e-9) {
        while (hi < nhold && t >= hold[hi][0]) rest(hold[hi++][1]);
        double dt = S.cfl * h / (S.c0 + umax); if (t + dt > S.end) dt = S.end - t;
        #pragma omp parallel for
        for (int i = 0; i < n; i++) { f[P][i] = cs2 * (f[D][i] - RHO); room[i] = f[M][i] / f[D][i]; mu[i] = RHO * (S.alpha * S.c0 * h / 10 + f[NUT][i]); }
        forces(); umax = 0; double z0 = S.ks / 30, damp = t < S.ramp ? exp(-dt * 2 * (1 - t / S.ramp)) : 1;
        #pragma omp parallel for reduction(max:umax)
        for (int i = 0; i < n; i++) { double a = ax[i], e = ay[i], u = f[U][i], v = f[V][i], w = f[W][i]; int c = bedat(f[X][i], f[Y][i]); double hg = f[Z][i] - zb[c]; if (hg < S.dp) { double sp = hypot(u, v), k = KAPPA / log(fmax(hg / z0, 3)), dr = k * k * sp / S.dp; dr = 1 / (1 + dr * dt); u *= dr; v *= dr; }
            u = (u + a * dt) * damp; v = (v + e * dt) * damp; w = (w + az[i] * dt) * damp; f[U][i] = u; f[V][i] = v; f[W][i] = w; f[NUT][i] = S.cs * S.cs * S.dp * S.dp * sqrtf(s2[i]); double m = u*u + v*v + w*w; if (m > umax) umax = m; }
        umax = sqrt(umax); if (!(umax < 60)) { fprintf(stderr, "blew up at t = %g s\n", t); return 1; }
        for (int g = 0; g < NG; g++) { double o = table(op[g], nop[g], t); gatev[g] = (table(op[g], nop[g], t + dt) - o) / dt; gateo[g] = o; }
        #pragma omp parallel for
        for (int i = 0; i < n; i++) { cm[i] = f[MUD][i] / f[VOL][i]; csa[i] = f[SAND][i] / f[VOL][i]; mu[i] = f[NUT][i] + 1e-4; }
        density(dt);
        long bad = 0;
        #pragma omp parallel for reduction(+:bad)
        for (int i = 0; i < n; i++) { f[D][i] += dd[i] * dt; f[X][i] += f[U][i] * dt; f[Y][i] += f[V][i] * dt; f[Z][i] += f[W][i] * dt; R a = f[MUD][i] + q1[i] * dt * f[VOL][i], e = f[SAND][i] + q2[i] * dt * f[VOL][i]; f[MUD][i] = a; f[SAND][i] = e; int c = bedat(f[X][i], f[Y][i]); double under = zb[c] - f[Z][i]; if (under > 0) { f[Z][i] = zb[c] + .2 * S.dp; f[W][i] = 0; } bad += back(i); }
        caught += bad;
        if (step % 5 == 0) { bedstep(5 * dt, t); }
        /* the ends move so that each approach acts as an endless canal at its own level */
        if (step % 10 == 0) for (int e = 0; e < 2; e++) { double x0 = e ? S.xb + wallpos[1] : S.xa + wallpos[0], lv = e ? level_near(x0 - 3, x0) : level_near(x0, x0 + 3), depth = S.level[e * 2] - S.floor, want = sqrt(G / depth) * (S.level[e * 2] - lv); want = fmax(fmin(want, 1), -1) * (t < S.ramp ? 0 : 1); wallv[e] += .3 * ((e ? -want : want) - wallv[e]); }
        for (int e = 0; e < 2; e++) wallpos[e] += wallv[e] * dt;
        t += dt; step++; if (t >= nextb) { heights(); nextb = t + .5; } walls(); bin(n, f, FIELDS, g_, start); for (int k = 0; k < FIELDS; k++) { R *q = f[k]; f[k] = g_[k]; g_[k] = q; }
        if (t >= nextl) { nextl += S.log; double v[2] = {0, 0}, m1 = 0, m2 = 0; 
            #pragma omp parallel for reduction(+:v[:2], m1, m2)
            for (int i = 0; i < n; i++) { if (f[X][i] < gx[0]) v[0] += f[VOL][i]; if (f[X][i] > gx[1]) v[1] += f[VOL][i]; m1 += f[MUD][i]; m2 += f[SAND][i]; }
            double q0 = vt > 0 ? 2 * (v[0] - vol0[0]) / (t - vt) : 0, qq = vt > 0 ? 2 * (vol0[1] - v[1]) / (t - vt) : 0; vol0[0] = v[0]; vol0[1] = v[1]; vt = t;
            fprintf(lg, "%.3f %.4f %.4f %.4f %.4f %.4f %.3f %.3f %.4f %.4f %.4f %.4f %.4f %.4f %.3f\n", t, gateo[0], gateo[1], level_near(gx[0] - 12, gx[0] - 2), level_near(gx[0] + 2, gx[1] - 2), level_near(gx[1] + 2, gx[1] + 12), q0, qq, m1, m2, ledger[0], ledger[1], ledger[2], ledger[3], umax); fflush(lg); }
        if (t >= nextf) { save(fr, t); nextf += S.frame; }
        if (step % 2000 == 0) { double s = omp_get_wtime() - begin; printf("t = %.1f s, %ld steps, %.0f s, %.1f million particles a second, fastest %.1f m/s\n", t, step, s, step * (double)n / s / 1e6, umax); fflush(stdout); }
    }
    while (hi < nhold) rest(hold[hi++][1]);
    save(fr, t); fclose(fr); fclose(lg); snprintf(name, 1024, "%s.bed", argv[3]); FILE *o = fopen(name, "wb"); fwrite(base, 8, N, o); fwrite(fresh, 16, N, o); fwrite(native, 16, N, o); fclose(o); printf("done %ld steps %.0f s, %ld grains put back out of solid ground\n", step, omp_get_wtime() - begin, caught); return 0;
}
