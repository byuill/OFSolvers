# SPDX-License-Identifier: GPL-3.0-or-later
import numpy as np
import pytest

pytest.importorskip('scipy')
import river3d as r


def channel(nx=150, ny=2, n=30, h=10., dx=400.):
    x, y = (np.arange(k) * dx + dx / 2 for k in (nx, ny)); flat = np.zeros((nx, ny))
    return r.build(x, y, flat, flat + h, flat == 0, lambda i, j, s: {'-x': 'inlet', '+x': 'outlet'}.get(s, 'banks'), n, .01)


def test_mesh_is_closed_and_ordered():
    rng = np.random.default_rng(1); x, y = np.arange(12) * 25., np.arange(9) * 25.; bed = rng.uniform(-9, 0, (12, 9)); wet = rng.random((12, 9)) > .2
    m = r.build(x, y, bed, np.full(bed.shape, 2.), wet, lambda i, j, s: 'banks', 8); _, a = m.area(); n = len(m.neighbour)
    around = np.zeros((m.cells, 3)); np.add.at(around, m.owner, a); np.add.at(around, m.neighbour, -a[:n]); assert np.abs(around).max() < 1e-9
    assert (np.diff(m.owner[:n]) >= 0).all() and (m.owner[:n] < m.neighbour).all() and (a[:n].sum(1) > 0).all()
    c = m.area()[0]; vol = np.zeros(m.cells); np.add.at(vol, m.owner, (c * a).sum(1) / 3); np.add.at(vol, m.neighbour, -(c * a)[:n].sum(1) / 3); assert vol.min() > 0 and vol.sum() == pytest.approx(m.centres()[1].sum(), rel=1e-3)


def test_sand_takes_rouses_profile_and_none_is_lost():
    m = channel(); h, star, ws = 10., .08, .015; z = m.centres()[0][0]; count = len(m.where); _, a = m.area()
    speed = np.tile(star / r.KAPPA * np.log(z / .001), count); nut = np.tile(r.KAPPA * star * z * (1 - z / h), count); phi = np.where(np.abs(a[:, 0]) > 1, a[:, 0] * speed[m.owner], 0.)
    C = r.carry(m, phi, nut, ws, np.full(count, ws * 1e-3), 1., np.zeros(m.patches['inlet'][1])); got = C.reshape(count, -1)[-2]
    rouse = got[0] * ((h - z) / z * z[0] / (h - z[0])) ** (ws / (r.KAPPA * star)); assert got[0] == pytest.approx(1e-3, rel=.03) and got[2:25] == pytest.approx(rouse[2:25], rel=.08)
    floor = m.dx ** 2 * ws; picked = floor * 1e-3 * count - floor * C[m.owner[slice(*np.cumsum(m.patches['bed']))]].sum(); assert picked == pytest.approx(r.through(m, 'outlet', phi, C).sum(), rel=1e-6)
