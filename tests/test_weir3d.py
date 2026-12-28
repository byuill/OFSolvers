# SPDX-License-Identifier: GPL-3.0-or-later
import numpy as np
import pytest

pytest.importorskip('scipy'); pytest.importorskip('numba')
import bay3d as b
import river3d as r
import weir3d as w


def test_rough_length_gives_back_mannings_n():
    ks, h = w.ks_of(.0225), 25.; speed = np.log(h / (ks / 30)) - 1; assert h ** (1 / 6) / np.sqrt(r.G) * r.KAPPA / speed == pytest.approx(.0225, rel=.12)       # a power law and a log law agree this well over the depths here


def test_no_swirl_keeps_the_water():
    x = np.arange(6) * 50.; bed = np.tile(-np.linspace(5, 12, 6), (6, 1)); m = r.build(x, x, bed, np.zeros((6, 6)), bed < 0, lambda i, j, s: {'-x': 'inlet', '+x': 'outlet'}.get(s, 'banks'), 8); n = 8; ni = len(m.neighbour)
    rng = np.random.default_rng(2); psi = rng.random((7, 7)); phi = np.zeros(len(m.faces)); c, a = m.area(); i, j = m.where[m.owner // n].T; k = m.owner % n; wavy = (np.arange(n) - 3.5) / n + 1           # any flow through columns, uneven over the depth
    east, north = np.abs(a[:, 0]) > 1, np.abs(a[:, 1]) > 1; phi[east] = np.sign(a[east, 0]) * 9 * wavy[k[east]]; phi[north] = 0
    up = np.nonzero(m.owner[:ni] // n == m.neighbour // n)[0]; net = lambda q: np.bincount(m.owner, q, m.cells) - np.bincount(m.neighbour, q[:ni], m.cells)
    phi[up] = -np.cumsum(net(phi).reshape(-1, n), 1).ravel()[m.owner[up]]; assert np.abs(net(phi)).max() < 1e-9
    flat = w.level_out(m, phi); assert np.abs(net(flat)).max() < 1e-9 and flat[slice(*np.cumsum(m.patches['outlet']))].sum() == pytest.approx(phi[slice(*np.cumsum(m.patches['outlet']))].sum())
    first = np.nonzero(east[:ni] & (m.owner[:ni] // n == 0))[0]; assert flat[first] == pytest.approx(flat[first].sum() * np.diff(m.edges))


def test_bay_has_its_crests_and_pier(tmp_path):
    x, y, z = b.grid(.4); o = b.blocks(x, y, z); patches, number = b.write_mesh(x, y, z, o, tmp_path); g = b.SITE; i = np.argmin(abs(x - 1.2)); height = np.where(o[i], 0, np.diff(z)).sum(1) + g['floodway']
    assert height[0] == pytest.approx(g['low']) and height[-1] == pytest.approx(g['high']) and height.max() == pytest.approx(z[-1]) and set(patches) == {'inlet', 'outlet', 'air', 'sides', 'ground'} and number.max() + 1 == o.sum()


def test_field_files_read_back(tmp_path):
    v = np.arange(12.); f = tmp_path / 'p'; f.write_text(w.field('volScalarField', 'p', '[0 0 0 0 0 0 0]', '3', dict(a=dict(type='fixedValue', value=v), b=dict(type='fixedValue', value='uniform 2'))).replace('a {', '\n    a\n{').replace('b {', '\n    b\n{').replace(' value ', '\n value '))
    assert r.read_list(f, 'a') == pytest.approx(v) and r.read_list(f, 'b')[0] == 2
