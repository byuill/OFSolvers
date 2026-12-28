# SPDX-License-Identifier: GPL-3.0-or-later
import math

import numpy as np
import pytest

pytest.importorskip('numba')
import river2d as r


def channel(nx, ny, z, dx=10., rough=0., level=0., **more):
    kind = np.zeros((nx + 2, ny + 2), int); kind[1:-1, 1:-1] = r.WATER
    ground = np.zeros_like(kind, float); ground[:] = z
    return r.River(dx, ground, kind, np.full(kind.shape, float(rough)), np.full(kind.shape, float(level)), **more)


def test_still_water_stays_still_over_a_rough_wet_and_dry_bed():
    rng = np.random.default_rng(2); m = channel(40, 30, rng.uniform(-3, 1.5, (42, 32))); before = m.water; m.run(300.)
    wet = m.h > .05; assert abs((m.h + m.z)[wet]).max() < 1e-9 and np.hypot(m.qx, m.qy).max() < 1e-9 and m.water == pytest.approx(before, rel=1e-12)


@pytest.mark.parametrize('along', [0, 1])
def test_dam_break_matches_stoker(along):
    n = 400; m = channel(*((n, 3) if along == 0 else (3, n)), 0., dx=1.); s = (np.arange(n + 2) - .5)
    first = np.where(s < n / 2, 2., .5); m.h[:] = first[:, None] if along == 0 else first[None, :]; m.h[m.kind == 0] = 0; m.run(20.)
    c1, c0 = math.sqrt(r.G * 2), math.sqrt(r.G * .5); low, high = .5, 2.       # middle depth from the two jump conditions
    for _ in range(80):
        h = (low + high) / 2; f = 2 * (c1 - math.sqrt(r.G * h)) - (h - .5) * math.sqrt(r.G / 2 * (h + .5) / (h * .5)); low, high = (h, high) if f > 0 else (low, h)
    um = 2 * (c1 - math.sqrt(r.G * h)); shock = h * um / (h - .5); x = s - n / 2; cm = math.sqrt(r.G * h)
    exact = np.where(x < -c1 * 20, 2., np.where(x < (um - cm) * 20, (2 * c1 - x / 20) ** 2 / 9 / r.G, np.where(x < shock * 20, h, .5)))
    got = m.h[:, 2] if along == 0 else m.h[2, :]
    assert abs(got - exact)[1:-1].mean() < .012


def test_sloping_channel_runs_at_mannings_depth_and_keeps_its_water():
    nx, slope, q, n = 100, 1e-3, 4., .03; deep = (q * n / math.sqrt(slope)) ** .6; dx = 20.; x = np.arange(nx + 2) * dx
    kind = np.zeros((nx + 2, 7), int); kind[1:-1, 1:-1] = r.WATER; kind[0, 1:-1] = r.INFLOW; kind[-1, 1:-1] = r.STAGE
    z = np.repeat(-slope * x[:, None], 7, 1); m = r.River(dx, z, kind, np.full(z.shape, n), z + deep * .8)
    end = kind == r.STAGE
    for _ in range(40):
        m.ends(q * 5 * dx, [(end, float(z[-1, 1] + deep))]); m.run(200.)
    assert m.h[5:-5, 1:-1] == pytest.approx(deep, rel=.01) and m.outflow[0] == pytest.approx(q * 5 * dx, rel=.002)


def weir_box(crest, right, share=1., **more):
    m = channel(6, 9, -4., level=1., **more); m.kind[:, 5] = 0; m.h[:, 5] = 0
    a = np.array([(i, 4) for i in range(1, 7)]); m.weir_from, m.weir_to, m.crest = a, a + [0, 2], np.full(6, crest); m.length = np.full(6, share * m.dx); m.leak = np.zeros(6); m.passed = np.zeros(6)
    m.h[1:-1, 6:-1] = max(right + 4., 0.); return m


def test_weir_flow_free_drowned_and_balanced():
    m = weir_box(0., -3.); before = m.water; m.run(.02); assert m.over == pytest.approx(1.66 * 60 * 1 ** 1.5, rel=.02) and m.water == pytest.approx(before, rel=1e-12)
    m = weir_box(0., .5); m.run(.02); assert m.over == pytest.approx(1.66 * 60 * (1 - .5 ** 1.5) ** .385, rel=.02)
    m = weir_box(0., 1.); m.run(5.); assert m.over < 1e-6


def test_skimming_table_is_the_rouse_profile():
    s = np.linspace(.05, 1, 200001); mid = (s[1:] + s[:-1]) / 2
    for p, z in ((.5, .8), (1.2, .5), (0., .7)):
        c = ((1 - mid) / mid * .05 / .95) ** p; w = s[1] - s[0]; average = c.sum() * w + .05
        assert r.look(p, z, r.SKIM) == pytest.approx(c[mid > z].sum() * w / (1 - z) / average, rel=.02)
    assert r.look(.6, 0., r.SKIM) == pytest.approx(1.) and r.look(1., .9, r.SKIM) < r.look(.5, .9, r.SKIM) < 1


def test_sand_settles_out_at_the_right_rate_and_none_is_lost():
    m = channel(4, 4, -5., sizes=(2e-4,), share=(1.,)); m.m[m.kind == 1] = 5 * 1e-4; m.run(30., morph=1e-9, every=1)
    assert m.m[2, 2, 0] / 5e-4 == pytest.approx(math.exp(-m.ws[0] * np.interp(59.9, np.arange(61), r.NEAR) / 5 * 30), rel=.05)   # still water: nearly all of it near the bed
    assert m.ws[0] == pytest.approx(.0245, rel=.15)


def test_river_bed_and_floodway_sand_budget():
    nx = 60; kind = np.zeros((nx + 2, 12), int); kind[1:-1, 1:-1] = r.WATER; kind[0, 1:-1] = r.INFLOW; kind[-1, 1:-1] = r.STAGE; z = np.full(kind.shape, -8.); z[30:, :] = -5.
    m = r.River(50., z, kind, np.full(z.shape, .025), np.zeros(z.shape), sizes=(1.5e-4, 3e-4), share=(.6, .4), endless=np.repeat((np.arange(nx + 2) < 30)[:, None], 12, 1)); end = kind == r.STAGE
    for _ in range(20):
        m.ends(8. * 10 * 50, [(end, 0.)]); m.run(300., morph=1.)
    held = m.m[kind == 1].sum() * 2500; ground = m.bed[kind == 1].sum() * 2500
    assert m.gone[1].sum() == pytest.approx(m.gone[2].sum() + held + ground, rel=2e-3)
    assert ((m.z - m.start) * .6 == pytest.approx(m.bed.sum(2), abs=1e-12)) and (m.bed[~m.endless] >= -1e-15).all()


def test_sand_drifts_to_the_inside_of_a_bend():
    n = 60; kind = np.zeros((n + 2, n + 2), int); x = (np.arange(n + 2) - .5) * 20.; X, Y = np.meshgrid(x, x, indexing='ij'); R = np.hypot(X, Y); kind[1:-1, 1:-1] = np.where((R < 1100) & (R > 500), 1, 0)[1:-1, 1:-1]
    def shift(bend):
        m = r.River(20., np.full(kind.shape, -10.), kind, np.full(kind.shape, .025), np.zeros(kind.shape), sizes=(2e-4,), share=(1.,), bend=bend); on = kind == 1
        m.qx, m.qy = np.where(on, -10 * Y / R, 0) * 1.5, np.where(on, 10 * X / R, 0) * 1.5; m.m[on] = 1e-3; q = m.m.copy(); left = on & (abs(X - Y) < 250); before = (q[..., 0] * R)[left].sum()
        a = (np.zeros((n + 3, n + 2)), np.zeros((n + 2, n + 3))); none = np.zeros((0, 2), int); m.endless[:] = False
        r.move_sand(m.h, m.qx, m.qy, m.z, m.kind, m.sand_rough, m.m, m.bed, m.p, m.endless, m.d, m.ws * 1e-9, *a, none, none, np.zeros(0), np.zeros(0), 20., 10., 1., .4, False, 1., r.SKIM, r.NEAR, m.gone, m.lo, m.hi, bend, r.BEND)
        inner, outer = on & (R < 620) & (R > 540), on & (R > 980) & (R < 1060); return float(m.m[inner].mean() - 1e-3), float(m.m[outer].mean() - 1e-3), float(m.m.sum() / q.sum())
    a, b, kept = shift(1.); assert a > b and kept == pytest.approx(1, abs=1e-9) and shift(0.)[:2] == pytest.approx((0, 0), abs=1e-9)
    assert (np.diff(r.BEND[:20]) > 0).all() and abs(r.BEND[0]) < 1e-9
