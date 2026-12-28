# SPDX-License-Identifier: GPL-3.0-or-later
"""Depth-averaged river flow with suspended sand and a changing bed, on square cells.

    dh/dt + div(hu) = 0
    d(hu)/dt + div(h u u) + g h grad(level) = -g n^2 |u| u / h^(1/3)
    d(hC)/dt + div(h u C R) = K (Ceq - C)        for each sand size

Shallow-water equations by finite volumes: HLLC fluxes, second order in space and time, hydrostatic
reconstruction so that still water stays still over any bed, and wetting and drying. Ceq is Engelund and
Hansen's total load. K is settling speed times how much denser the sand is near the bed than on average.

R is what a depth-averaged model usually misses. Sand rides low in the water, so where water climbs a
step (a bank, or a weir crest) only the upper, clearer part goes over. R is the concentration above the step
over the average, from the Rouse profile. Set `skim` False to switch it off and move the average instead.

`morph` speeds up the bed: each second of flow counts as that many seconds of bed change."""
import math
from dataclasses import dataclass, field

import numpy as np
from numba import njit, prange

G, KAPPA, EXCESS, NU, DRY = 9.81, .41, 1.65, 1e-6, .01
WALL, WATER, STAGE, INFLOW, LAKE = 0, 1, 2, 3, 4                    # kinds of cell; the last three are outside the model. LAKE is a second level-held end, counted apart


def bend_table(spin=6., points=400):
    """How fast sand drifts towards the inside of a bend, over speed x depth / radius, by Rouse power (0 to 6).

    The cross-flow is taken as spin (2s - 1), s being height over depth: inwards at the bed, outwards at the surface."""
    s = np.linspace(.05, 1, points + 1); mid = (s[1:] + s[:-1]) / 2; out = np.zeros(61)
    for i, p in enumerate(np.linspace(0, 6, 61)):
        c = ((1 - mid) / mid * .05 / .95) ** p; w = s[1] - s[0]; out[i] = -spin * ((c * (2 * mid - 1)).sum() * w - .05 * .95) / (c.sum() * w + .05)
    return out


def settling(d):
    """Ferguson and Church (2004), m/s, natural sand."""
    return EXCESS * G * d * d / (18 * NU + math.sqrt(.75 * 1.0 * EXCESS * G * d ** 3))


def skim_table(powers=61, steps=50, points=400):
    """Mean concentration above a step over the depth average, by Rouse power (0 to 6) and step height over depth (0 to .98)."""
    s = np.linspace(.05, 1, points + 1); mid = (s[1:] + s[:-1]) / 2; out = np.ones((powers, steps)); near = np.ones(powers)
    for i, p in enumerate(np.linspace(0, 6, powers)):
        c = ((1 - mid) / mid * .05 / .95) ** p; up = np.cumsum(c[::-1])[::-1] * (s[1] - s[0]); average = (up[0] + .05) / 1.
        near[i] = 1 / average                                       # uniform below the reference height
        for k, z in enumerate(np.linspace(0, .98, steps)):
            total = up[0] + .05 - z if z < .05 else np.interp(z, s[:-1], up)
            out[i, k] = min(total / (1 - z) / average, 1.)
    return out, near


SKIM, NEAR = skim_table(); BEND = bend_table()


@njit(cache=True, inline='always', error_model='numpy')
def look(p, z, table):
    a = min(max(p, 0.), 5.999) * 10; b = min(max(z, 0.), .9799) / .02
    i, k = int(a), int(b); a -= i; b -= k
    return (1 - a) * ((1 - b) * table[i, k] + b * table[i, k + 1]) + a * ((1 - b) * table[i + 1, k] + b * table[i + 1, k + 1])


@njit(cache=True, inline='always', error_model='numpy')
def hllc(hl, ul, vl, hr, ur, vr):
    """Mass, normal and sideways momentum through a face."""
    if hl < 1e-9 and hr < 1e-9:
        return 0., 0., 0.
    cl, cr = math.sqrt(G * hl), math.sqrt(G * hr)
    if hl < 1e-9:
        sl, sr = ur - 2 * cr, ur + cr
    elif hr < 1e-9:
        sl, sr = ul - cl, ul + 2 * cl
    else:
        hs = ((cl + cr) / 2 + (ul - ur) / 4) ** 2 / G; us = (ul + ur) / 2 + cl - cr
        ql = math.sqrt((hs + hl) * hs / (2 * hl * hl)) if hs > hl else 1.
        qr = math.sqrt((hs + hr) * hs / (2 * hr * hr)) if hs > hr else 1.
        sl, sr = ul - cl * ql, ur + cr * qr
    fl, fr = hl * ul, hr * ur; ml, mr = fl * ul + G * hl * hl / 2, fr * ur + G * hr * hr / 2
    if sl >= 0:
        return fl, ml, fl * vl
    if sr <= 0:
        return fr, mr, fr * vr
    m = (sr * fl - sl * fr + sl * sr * (hr - hl)) / (sr - sl)
    n = (sr * ml - sl * mr + sl * sr * (fr - fl)) / (sr - sl)
    return m, n, m * (vl if m >= 0 else vr)


@njit(cache=True, inline='always', error_model='numpy')
def minmod(a, b):
    return 0. if a * b <= 0 else (a if abs(a) < abs(b) else b)


@njit(cache=True, error_model='numpy')
def face(kl, kr, hl, ul, vl, zl, hr, ur, vr, zr):
    """Flux between two states, and the pressure each side feels from the bed step between them."""
    if kl == WATER and kr == WATER or kl in (STAGE, LAKE) or kr in (STAGE, LAKE):
        zf = max(zl, zr); a, c = max(hl + zl - zf, 0.), max(hr + zr - zf, 0.)
        m, n, t = hllc(a, ul, vl, c, ur, vr)
        return m, n + G / 2 * (hl * hl - a * a), n + G / 2 * (hr * hr - c * c), t
    if kl == INFLOW or kr == INFLOW:                                # ghost holds the inflow per metre in u, depth from inside
        q, h = (ul, hr) if kl == INFLOW else (ur, hl)
        n = q * q / max(h, .1) + G * h * h / 2
        return q, n, n, 0.
    return 0., G / 2 * hl * hl, G / 2 * hr * hr, 0.                 # wall


@njit(parallel=True, cache=True, error_model='numpy', fastmath={'contract', 'reassoc', 'arcp', 'nsz'})
def rates(h, qx, qy, z, kind, dx, fx, fy, dh, dqx, dqy, still, lo, hi, work):
    """Rates of change. fx, fy receive the water passing each face, m2/s. Row i has water only from lo[i] to hi[i]."""
    nx, ny = h.shape; u, v, xl, xr, xt, yl, yr, yt, sx, sy = work
    for i in prange(nx):
        for j in range(max(lo[i] - 1, 0), min(hi[i] + 2, ny)):
            u[i, j] = v[i, j] = 0.; sx[i, j, :] = 0.; sy[i, j, :] = 0.
            if h[i, j] > DRY and kind[i, j] in (WATER, STAGE, LAKE):
                u[i, j], v[i, j] = qx[i, j] / h[i, j], qy[i, j] / h[i, j]
            elif kind[i, j] == INFLOW:
                u[i, j] = qx[i, j]
    # Slopes of level, depth and speed; flat next to walls and nearly dry cells
    for i in prange(1, nx - 1):
        for j in range(lo[i], hi[i] + 1):
            if kind[i, j] != WATER or h[i, j] < still:
                continue
            e = h[i, j] + z[i, j]
            if kind[i - 1, j] == WATER and kind[i + 1, j] == WATER and h[i - 1, j] > still and h[i + 1, j] > still:
                sx[i, j, 0] = minmod(e - h[i - 1, j] - z[i - 1, j], h[i + 1, j] + z[i + 1, j] - e); sx[i, j, 1] = minmod(h[i, j] - h[i - 1, j], h[i + 1, j] - h[i, j])
                sx[i, j, 2] = minmod(u[i, j] - u[i - 1, j], u[i + 1, j] - u[i, j]); sx[i, j, 3] = minmod(v[i, j] - v[i - 1, j], v[i + 1, j] - v[i, j])
            if kind[i, j - 1] == WATER and kind[i, j + 1] == WATER and h[i, j - 1] > still and h[i, j + 1] > still:
                sy[i, j, 0] = minmod(e - h[i, j - 1] - z[i, j - 1], h[i, j + 1] + z[i, j + 1] - e); sy[i, j, 1] = minmod(h[i, j] - h[i, j - 1], h[i, j + 1] - h[i, j])
                sy[i, j, 2] = minmod(v[i, j] - v[i, j - 1], v[i, j + 1] - v[i, j]); sy[i, j, 3] = minmod(u[i, j] - u[i, j - 1], u[i, j + 1] - u[i, j])
    for i in prange(1, nx):
        for j in range(min(lo[i - 1], lo[i]), max(hi[i - 1], hi[i]) + 1):
            a, b = kind[i - 1, j], kind[i, j]
            if a != WATER and b != WATER:
                continue
            hl, hr = h[i - 1, j] + sx[i - 1, j, 1] / 2, h[i, j] - sx[i, j, 1] / 2
            zl, zr = h[i - 1, j] + z[i - 1, j] + sx[i - 1, j, 0] / 2 - hl, h[i, j] + z[i, j] - sx[i, j, 0] / 2 - hr
            fx[i, j], xl[i, j], xr[i, j], xt[i, j] = face(a, b, hl, u[i - 1, j] + sx[i - 1, j, 2] / 2, v[i - 1, j] + sx[i - 1, j, 3] / 2, zl, hr, u[i, j] - sx[i, j, 2] / 2, v[i, j] - sx[i, j, 3] / 2, zr)
    for i in prange(1, nx - 1):
        for j in range(lo[i], hi[i] + 2):
            a, b = kind[i, j - 1], kind[i, j]
            if a != WATER and b != WATER:
                continue
            hl, hr = h[i, j - 1] + sy[i, j - 1, 1] / 2, h[i, j] - sy[i, j, 1] / 2
            zl, zr = h[i, j - 1] + z[i, j - 1] + sy[i, j - 1, 0] / 2 - hl, h[i, j] + z[i, j] - sy[i, j, 0] / 2 - hr
            fy[i, j], yl[i, j], yr[i, j], yt[i, j] = face(a, b, hl, v[i, j - 1] + sy[i, j - 1, 2] / 2, u[i, j - 1] + sy[i, j - 1, 3] / 2, zl, hr, v[i, j] - sy[i, j, 2] / 2, u[i, j] - sy[i, j, 3] / 2, zr)
    for i in prange(1, nx - 1):
        for j in range(lo[i], hi[i] + 1):
            if kind[i, j] != WATER:
                continue
            # Bed slope inside the cell: level slope less depth slope, times the mean depth
            inx, iny = -G * h[i, j] * (sx[i, j, 0] - sx[i, j, 1]), -G * h[i, j] * (sy[i, j, 0] - sy[i, j, 1])
            dh[i, j] = (fx[i, j] - fx[i + 1, j] + fy[i, j] - fy[i, j + 1]) / dx
            dqx[i, j] = (xr[i, j] - xl[i + 1, j] + yt[i, j] - yt[i, j + 1] + inx) / dx
            dqy[i, j] = (yr[i, j] - yl[i, j + 1] + xt[i, j] - xt[i + 1, j] + iny) / dx


@njit(parallel=True, cache=True, error_model='numpy', fastmath={'contract', 'reassoc', 'arcp', 'nsz'})
def advance(h, qx, qy, kind, rough, dt, dh, dqx, dqy, h2, qx2, qy2, lo, hi):
    nx, ny = h.shape
    for i in prange(nx):
        for j in range(max(lo[i] - 1, 0), min(hi[i] + 2, ny)):
            if kind[i, j] != WATER:
                h2[i, j], qx2[i, j], qy2[i, j] = h[i, j], qx[i, j], qy[i, j]
                continue
            d = max(h[i, j] + dt * dh[i, j], 0.); a, b = qx[i, j] + dt * dqx[i, j], qy[i, j] + dt * dqy[i, j]
            if d < DRY:
                a = b = 0.
            else:                                                   # friction taken at the new speed, solved exactly
                c = dt * G * rough[i, j] ** 2 / d ** (7 / 3); s = math.sqrt(a * a + b * b); r = 2 / (1 + math.sqrt(1 + 4 * c * s)); a *= r; b *= r
            h2[i, j], qx2[i, j], qy2[i, j] = d, a, b


@njit(parallel=True, cache=True, error_model='numpy', fastmath={'contract', 'reassoc', 'arcp', 'nsz'})
def blend(h, qx, qy, h2, a2, b2, kind, fx, fy, gx, gy, ax, ay, dt, lo, hi):
    for i in prange(h.shape[0]):
        for j in range(max(lo[i] - 1, 0), min(hi[i] + 2, h.shape[1])):
            if kind[i, j] == WATER:
                h[i, j] = (h[i, j] + h2[i, j]) / 2; qx[i, j] = (qx[i, j] + a2[i, j]) / 2; qy[i, j] = (qy[i, j] + b2[i, j]) / 2
    for i in prange(ax.shape[0]):
        for j in range(ax.shape[1]):
            ax[i, j] += (fx[i, j] + gx[i, j]) * dt / 2
    for i in prange(ay.shape[0]):
        for j in range(ay.shape[1]):
            ay[i, j] += (fy[i, j] + gy[i, j]) * dt / 2


@njit(cache=True, error_model='numpy')
def fastest(h, qx, qy, kind, lo, hi):
    top = 0.
    for i in range(h.shape[0]):
        for j in range(lo[i], hi[i] + 1):
            if kind[i, j] == WATER and h[i, j] > DRY:
                top = max(top, (abs(qx[i, j]) + abs(qy[i, j])) / h[i, j] + 2 * math.sqrt(G * h[i, j]))
    return top


@njit(cache=True, error_model='numpy')
def over_weir(h, qx, qy, z, a, b, crest, length, coefficient, leak, dx, dt, passed):
    """Water over each stretch of weir between river cell a and floodway cell b. Returns the total, m3/s."""
    total = 0.
    for k in range(len(crest)):
        i, j, m, n = a[k, 0], a[k, 1], b[k, 0], b[k, 1]
        up, down = h[i, j] + z[i, j] - crest[k], h[m, n] + z[m, n] - crest[k]
        q = 0.
        if up > 0 and h[i, j] > .05 and up > down:
            q = coefficient * (length[k] + leak[k]) * up ** 1.5
            if down > 0:
                q *= max(1 - (down / up) ** 1.5, 0.) ** .385        # Villemonte
            q = min(q, .2 * h[i, j] * dx * dx / dt)
        v = q * dt / (dx * dx); r = 1 - v / max(h[i, j], .05)
        h[i, j] -= v; qx[i, j] *= r; qy[i, j] *= r; h[m, n] += v
        qy[m, n] += v * min(q / dx / max(h[m, n], .3), 3.)          # arrives moving into the floodway
        passed[k] += q * dt; total += q
    return total


@njit(parallel=True, cache=True, error_model='numpy', fastmath={'contract', 'reassoc', 'arcp', 'nsz'})
def move_sand(h, qx, qy, z, kind, rough, m, bed, share, endless, d, ws, fx, fy, a, b, crest, passed, dx, dt, morph, porosity, skim, supply, table, near, gone, lo, hi, bend, drift):
    """Carry, settle and pick up sand. m: sand held in the water, m; bed: loose sand on the ground by size, m of solid."""
    nx, ny, nk = m.shape; C, P, r = np.zeros_like(m), np.zeros_like(m), np.zeros_like(m); eq = np.zeros_like(m); f1, f2 = np.zeros((nx + 1, ny, nk)), np.zeros((nx, ny + 1, nk))
    for i in prange(nx):
        for j in range(lo[i], hi[i] + 1):
            if kind[i, j] != WATER or h[i, j] < 5 * DRY:
                continue
            u = math.sqrt(qx[i, j] ** 2 + qy[i, j] ** 2) / h[i, j]; chezy = h[i, j] ** (1 / 6) / rough[i, j]; star = max(u * math.sqrt(G) / chezy, 1e-4)
            loose = 0.
            for k in range(nk):
                loose += bed[i, j, k]
            for k in range(nk):
                C[i, j, k] = m[i, j, k] / h[i, j]; P[i, j, k] = min(ws[k] / (KAPPA * star), 5.99); r[i, j, k] = ws[k] * min(np.interp(P[i, j, k] * 10, np.arange(61.), near), 1 / .05)
                part = share[k] if endless[i, j] else (bed[i, j, k] / loose if loose > 1e-7 else 0.)
                eq[i, j, k] = part * .05 * u ** 4 / (math.sqrt(G) * chezy ** 3 * EXCESS ** 2 * d[k]) / h[i, j]
    for i in prange(1, nx):
        for j in range(1, ny - 1):
            q = fx[i, j]
            if q == 0:
                continue
            p = i - 1 if q > 0 else i; o = i if q > 0 else i - 1
            for k in range(nk):
                if kind[p, j] == INFLOW:
                    f1[i, j, k] = q * supply * eq[o, j, k]
                elif kind[p, j] == WATER:
                    R = look(P[p, j, k], (z[o, j] - z[p, j]) / max(h[p, j], .05), table) if skim and kind[o, j] == WATER else 1.
                    f1[i, j, k] = q * C[p, j, k] * R
    for i in prange(1, nx - 1):
        for j in range(1, ny):
            q = fy[i, j]
            if q == 0:
                continue
            p = j - 1 if q > 0 else j; o = j if q > 0 else j - 1
            for k in range(nk):
                if kind[i, p] == WATER:
                    R = look(P[i, p, k], (z[i, o] - z[i, p]) / max(h[i, p], .05), table) if skim and kind[i, o] == WATER else 1.
                    f2[i, j, k] = q * C[i, p, k] * R
    if bend > 0:
        sx, sy = np.zeros((nx, ny)), np.zeros((nx, ny))             # drift, m2/s of water, before the sand's own share
        for i in prange(1, nx - 1):
            for j in range(max(lo[i], 1), hi[i] + 1):
                if kind[i, j] != WATER or h[i, j] < 1:
                    continue
                g = np.zeros(4); good = True; u, v = qx[i, j] / h[i, j], qy[i, j] / h[i, j]
                for c, (a1, b1) in enumerate(((i + 1, j), (i - 1, j), (i, j + 1), (i, j - 1))):
                    if kind[a1, b1] != WATER or h[a1, b1] < 1:
                        good = False
                fast = math.sqrt(u * u + v * v)
                if not good or fast < .1:
                    continue
                ux, uy = (qx[i + 1, j] / h[i + 1, j] - qx[i - 1, j] / h[i - 1, j]) / (2 * dx), (qx[i, j + 1] / h[i, j + 1] - qx[i, j - 1] / h[i, j - 1]) / (2 * dx)
                vx, vy = (qy[i + 1, j] / h[i + 1, j] - qy[i - 1, j] / h[i - 1, j]) / (2 * dx), (qy[i, j + 1] / h[i, j + 1] - qy[i, j - 1] / h[i, j - 1]) / (2 * dx)
                turn = (u * u * vx - v * v * uy + u * v * (vy - ux)) / fast ** 3     # 1/radius, positive to the left, which is then the inside
                push = bend * fast * h[i, j] * min(max(h[i, j] * turn, -.05), .05)
                sx[i, j], sy[i, j] = -push * v / fast, push * u / fast
        for i in prange(2, nx - 1):
            for j in range(1, ny - 1):
                if kind[i, j] == WATER and kind[i - 1, j] == WATER:
                    q = (sx[i, j] + sx[i - 1, j]) * dt / 2; o = i - 1 if q > 0 else i
                    for k in range(nk):
                        f1[i, j, k] += q * C[o, j, k] * np.interp(P[o, j, k] * 10, np.arange(61.), drift)
        for i in prange(1, nx - 1):
            for j in range(2, ny - 1):
                if kind[i, j] == WATER and kind[i, j - 1] == WATER:
                    q = (sy[i, j] + sy[i, j - 1]) * dt / 2; o = j - 1 if q > 0 else j
                    for k in range(nk):
                        f2[i, j, k] += q * C[i, o, k] * np.interp(P[i, o, k] * 10, np.arange(61.), drift)
    for w in range(len(crest)):
        i, j, l, n = a[w, 0], a[w, 1], b[w, 0], b[w, 1]
        for k in range(nk):
            R = look(P[i, j, k], (crest[w] - z[i, j]) / max(h[i, j], .05), table) if skim else 1.
            s = min(passed[w] * C[i, j, k] * R / (dx * dx), .5 * m[i, j, k]); m[i, j, k] -= s; m[l, n, k] += s; gone[0, k] += s * dx * dx
    for i in range(1, nx):                                          # in and out through the open ends
        for j in range(1, ny):
            for one, two, f in ((kind[i - 1, j], kind[i, j], f1), (kind[i, j - 1], kind[i, j], f2)):
                if (one == WATER) == (two == WATER):
                    continue
                other, sign = (two, 1.) if one == WATER else (one, -1.)
                if other in (STAGE, LAKE):
                    for k in range(nk):
                        gone[2 if other == STAGE else 3, k] += sign * f[i, j, k] * dx
                elif other == INFLOW:
                    for k in range(nk):
                        gone[1, k] -= sign * f[i, j, k] * dx
    for i in prange(1, nx - 1):
        for j in range(lo[i], hi[i] + 1):
            if kind[i, j] != WATER:
                continue
            for k in range(nk):
                now = max(m[i, j, k] + (f1[i, j, k] - f1[i + 1, j, k] + f2[i, j, k] - f2[i, j + 1, k]) / dx, 0.)
                if h[i, j] < 5 * DRY:
                    new = 0. if h[i, j] < DRY else now * .5
                else:
                    x = dt * r[i, j, k] / h[i, j]; new = (now + x * eq[i, j, k] * h[i, j]) / (1 + x)
                fall = now - new
                if not endless[i, j] and fall < 0 and -fall * morph > bed[i, j, k]:
                    fall = -bed[i, j, k] / morph; new = now - fall
                m[i, j, k] = new; bed[i, j, k] += fall * morph; z[i, j] += fall * morph / (1 - porosity)


@dataclass
class River:
    """The state of a run. Arrays are [x, y] with one row of outside cells all round."""
    dx: float
    z: np.ndarray
    kind: np.ndarray
    rough: np.ndarray
    level: np.ndarray
    weir_from: np.ndarray = field(default_factory=lambda: np.zeros((0, 2), int))
    weir_to: np.ndarray = field(default_factory=lambda: np.zeros((0, 2), int))
    crest: np.ndarray = field(default_factory=lambda: np.zeros(0))
    coefficient: float = 1.66        # weir flow = coefficient x length x head^1.5, SI
    sizes: tuple = ()                # sand diameters, m
    share: tuple = ()                # of each in the river bed
    endless: np.ndarray = None       # where the bed is all sand; elsewhere only what has settled can move
    porosity: float = .4
    supply: float = 1.               # sand arriving over what the flow can carry
    skim: bool = True
    bend: float = 1.                 # strength of the drift of sand to the inside of bends; 0 leaves it out
    sand_rough: np.ndarray = None    # Manning n of grains and bedforms alone, which is what moves sand; plants and debris slow water without lifting any

    def __post_init__(self):
        self.z = self.z.astype(float).copy(); self.start = self.z.copy(); self.kind = self.kind.astype(np.int64); self.rough = self.rough * np.ones_like(self.z)
        if (self.kind[[0, -1]] == WATER).any() or (self.kind[:, [0, -1]] == WATER).any():
            raise ValueError('Leave a row of outside cells round the model')
        self.h = np.where(self.kind != WALL, np.maximum(self.level - self.z, 0.), 0.); self.qx, self.qy = np.zeros_like(self.h), np.zeros_like(self.h); self.time = 0.
        inside = self.kind != WALL; ny = self.kind.shape[1]; some = inside.any(1); self.lo = np.where(some, inside.argmax(1), ny).clip(1); self.hi = np.where(some, ny - 1 - inside[:, ::-1].argmax(1), 0).clip(max=ny - 2)
        self.sand_rough = self.rough if self.sand_rough is None else self.sand_rough * np.ones_like(self.z)
        n = len(self.sizes); self.d = np.array(self.sizes, float); self.ws = np.array([settling(q) for q in self.sizes]); self.p = np.array(self.share, float)
        self.m, self.bed = np.zeros(self.h.shape + (n,)), np.zeros(self.h.shape + (n,)); self.gone = np.zeros((4, n))   # over the weir, in, out down river, out to the lake; m3 solid
        self.endless = np.zeros(self.h.shape, bool) if self.endless is None else self.endless
        self.length, self.leak = np.zeros(len(self.crest)), np.zeros(len(self.crest)); self.passed = np.zeros(len(self.crest)); self.over = 0.; self.flow_out = 0.
        self.ax, self.ay = np.zeros((self.h.shape[0] + 1, self.h.shape[1])), np.zeros((self.h.shape[0], self.h.shape[1] + 1)); self.since = 0.; self.inlet = 0.

    def ends(self, inflow=0., stages=()):
        """Set river flow in, m3/s, shared by conveyance, and the level on given outside cells: ((mask, level), ...)."""
        self.inflow = inflow
        for where, level in stages:
            self.h[where] = np.maximum(level - self.z[where], 0.)
            i, j = np.where(where)                                  # outside water moves with the water inside
            for a, b in zip(i, j):
                for c, e in ((a - 1, b), (a, b - 1), (a + 1, b), (a, b + 1)):
                    if 0 <= c < self.h.shape[0] and 0 <= e < self.h.shape[1] and self.kind[c, e] == WATER:
                        r = self.h[a, b] / max(self.h[c, e], .1); self.qx[a, b], self.qy[a, b] = self.qx[c, e] * r, self.qy[c, e] * r

    def _feed(self):
        i, j = np.where(self.kind == INFLOW)
        if len(i):
            w = self.h[i + 1, j] ** (5 / 3) + 1e-9; self.qx[i, j] = self.inflow * w / w.sum() / self.dx

    def run(self, seconds, morph=0., every=8, cfl=.45):
        """Advance. Sand moves only when `morph` is above zero."""
        end = self.time + seconds; shape = self.h.shape; f = lambda: (np.zeros((shape[0] + 1, shape[1])), np.zeros((shape[0], shape[1] + 1)), np.zeros(shape), np.zeros(shape), np.zeros(shape))
        count = 0; one, two = f(), f(); h1, a1, b1, h2, a2, b2 = (np.zeros(shape) for _ in range(6)); lo, hi = self.lo, self.hi
        work = (np.zeros(shape), np.zeros(shape)) + tuple(np.zeros((shape[0] + 1, shape[1])) for _ in range(3)) + tuple(np.zeros((shape[0], shape[1] + 1)) for _ in range(3)) + (np.zeros(shape + (4,)), np.zeros(shape + (4,)))
        while self.time < end - 1e-9:
            if count % 10 == 0:
                limit = cfl * self.dx / max(fastest(self.h, self.qx, self.qy, self.kind, lo, hi), .1)
            dt = min(limit, end - self.time); self._feed()
            rates(self.h, self.qx, self.qy, self.z, self.kind, self.dx, *one, 20 * DRY, lo, hi, work); advance(self.h, self.qx, self.qy, self.kind, self.rough, dt, *one[2:], h1, a1, b1, lo, hi)
            rates(h1, a1, b1, self.z, self.kind, self.dx, *two, 20 * DRY, lo, hi, work); advance(h1, a1, b1, self.kind, self.rough, dt, *two[2:], h2, a2, b2, lo, hi)
            blend(self.h, self.qx, self.qy, h2, a2, b2, self.kind, one[0], one[1], two[0], two[1], self.ax, self.ay, dt, lo, hi)
            if len(self.crest):
                self.over = over_weir(self.h, self.qx, self.qy, self.z, self.weir_from, self.weir_to, self.crest, self.length, self.coefficient, self.leak, self.dx, dt, self.passed)
            self.since += dt; self.time += dt; count += 1
            if count % every == 0 or self.time >= end - 1e-9:
                if morph and len(self.d):
                    move_sand(self.h, self.qx, self.qy, self.z, self.kind, self.sand_rough, self.m, self.bed, self.p, self.endless, self.d, self.ws, self.ax, self.ay, self.weir_from, self.weir_to, self.crest, self.passed,
                              self.dx, self.since, morph, self.porosity, self.skim, self.supply, SKIM, NEAR, self.gone, lo, hi, self.bend, BEND)
                self.outflow = self._leaving(); self.ax[:] = 0; self.ay[:] = 0; self.passed[:] = 0; self.since = 0.
            if not math.isfinite(limit):
                raise RuntimeError('The flow became unstable')

    def _leaving(self):
        """Water leaving through the river end and to the lake, m3/s."""
        k, out = self.kind, []
        for end in (STAGE, LAKE):
            x = np.where((k[:-1] == WATER) & (k[1:] == end), 1, 0) - np.where((k[1:] == WATER) & (k[:-1] == end), 1, 0); y = np.where((k[:, :-1] == WATER) & (k[:, 1:] == end), 1, 0) - np.where((k[:, 1:] == WATER) & (k[:, :-1] == end), 1, 0)
            out.append(float(((self.ax[1:-1] * x).sum() + (self.ay[:, 1:-1] * y).sum()) * self.dx / self.since))
        return tuple(out)

    @property
    def water(self):
        return float(self.h[self.kind == WATER].sum() * self.dx ** 2)
