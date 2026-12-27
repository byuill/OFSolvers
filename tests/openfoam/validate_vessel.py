# SPDX-License-Identifier: GPL-3.0-or-later
"""Quick native checks of the vessel sources, on coarse meshes (minutes, two cores).

    python tests/openfoam/validate_vessel.py [WORK_FOLDER]

1. Slow barge: lift on the meshed hull equals the water it displaces.
2. Propeller: water in the slipstream is pushed aft, with the asked-for thrust and swirl.
3. Absorbing ends: a surge decays instead of bouncing.
4. Sediment: mass is conserved, and a bed that moves past the vessel keeps an exact ledger.
5. Lock: every gate type holds back half a metre of water, and passes it once open.
6. Rising: a moored vessel follows the water level as its chamber fills.
7. Salt: a wedge runs at the known speed and salt is conserved.
8. Tide: water starts at rest at a level between mesh lines, then follows a change made at the open end.
9. Steady stop: a towed barge's run ends early, with water fractions in bounds.
"""
import re
import sys
import tempfile
from dataclasses import replace
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import vessel_case as v


def check(name, ok, detail):
    print(f'{"PASS" if ok else "FAIL"}  {name}: {detail}', flush=True)
    return ok


def history(folder):
    path = sorted((folder / 'postProcessing/vessel').glob('*/forces.dat'), key=lambda p: float(p.parent.name))[-1]
    return np.loadtxt(path, ndmin=2)


def main():
    work = Path(sys.argv[1] if len(sys.argv) > 1 else tempfile.mkdtemp())
    hull = v.Hull(length=20, beam=6, draft=1.6, freeboard=1.)
    base = v.Case(speed=.3, width=24, depth=3, hull=hull, cell=1., cell_y=.6, cell_z=.12, ahead=1., astern=1.2)
    passed = []

    folder = v.build(base, work / 'float')
    v.solve(base, folder, 30, whole=True)
    meshed = v.read_stl(folder / 'hull-meshed.stl')
    if v.signed_volume(meshed) < 0:
        meshed = meshed[:, ::-1]
    lift, still = v.average(v.forces(folder))[0][2], v.buoyancy(meshed)[0]
    passed.append(check('flotation', abs(lift / still - 1) < .01, f'lift / displaced water = {lift / still:.4f}'))

    thrust = 4000.
    case = replace(base, speed=1., full=True, cell=.8, propeller=v.Propeller(radius=.8, depth=1.3, position=-1.5, thrust=thrust))
    folder = v.build(case, work / 'propeller')
    v.solve(case, folder, 25, whole=True)
    mesh = v.solution(folder)['internalMesh']
    c, u = mesh.cell_centers().points, np.asarray(mesh.cell_data['U'])
    x0 = -hull.length / 2 - 1.5
    # Outer part of the slipstream just behind the disk; swirl about the shaft, positive about the push direction.
    y, z = c[:, 1], c[:, 2] + 1.3
    r = np.hypot(y, z)
    jet = (c[:, 0] < x0 - .8) & (c[:, 0] > x0 - 2.5) & (r > .25) & (r < .8)
    speed, swirl = -u[jet, 0].mean(), ((y * u[:, 2] - z * u[:, 1]) / np.maximum(r, .1))[jet].mean()
    ideal = (case.speed ** 2 + 2 * thrust / (v.RHO * np.pi * .8 ** 2)) ** .5
    passed.append(check('slipstream', .5 * ideal < speed < 1.4 * ideal, f'{speed:.2f} m/s aft, momentum theory far behind an open propeller {ideal:.2f}'))
    passed.append(check('swirl', swirl > .05, f'{swirl:.2f} m/s in the direction of the torque'))
    said = re.findall(r'propeller0: thrust ([\d.]+) N', (folder / 'log.interFoam').read_text())
    passed.append(check('thrust', bool(said) and abs(float(said[-1]) - thrust) < 1, f'{said[-1] if said else "none"} N reported'))

    # A 0.3 m high block of extra water is released amidships with the hull held; compare late surge with and without damping.
    late = {}
    for damped in (True, False):
        case = replace(base, speed=.05)
        folder = v.build(case, work / f'surge-{damped}')
        f = folder / 'system/setFieldsDict'
        extra = '    boxToCell { box (-15 -100 -100) (15 100 0.3); fieldValues ( volScalarFieldValue alpha.water 1 ); }\n);\n'
        f.write_text(f.read_text().rstrip()[:-2] + extra)
        v.sh('setFields', folder, 'log.setFields')
        if not damped:
            f = folder / 'system/fvOptions'
            f.write_text(re.sub(r'waveDamping.*\n', '', f.read_text()))
        v.solve(replace(case, step=.004), folder, 45, whole=True)
        h = history(folder); h = h[h[:, 0] > 30]
        late[damped] = float(np.ptp(h[:, 1] + h[:, 4]))
    passed.append(check('absorbing ends', late[True] < .35 * late[False], f'late surge force {late[True]:.0f} N, without them {late[False]:.0f} N'))
    # Open ends, erodible bed and moving bed together; the ledger must account for every kilogram.
    q = v.Sediment(initial=.1, ahead=.2, bed_stress=.05, bank_stress=.05, bed_rate=1e-3, bank_rate=1e-3, grain=5e-5, rolling=True)
    case = replace(base, speed=1., side_slope=1.5, sediment=q)
    folder = v.build(case, work / 'sediment')
    v.solve(case, folder, 20, solver='sedimentInterFoam', whole=True)
    log = (folder / 'log.sedimentInterFoam').read_text()
    budget = np.array([[float(n) for n in m] for m in re.findall(r'suspended=(\S+) bed=(\S+) externalOut=(\S+) residual=(\S+) kg', log)])
    change = v.bed_change(case, folder)
    ledger = sum((p['change'].sum(0) * p['area']).sum() * case.cell * q.dry_density for p in (change['bed'], change['bankPort']))
    moved = budget[-1, 1] - budget[0, 1]
    passed.append(check('sediment mass', abs(budget[:, 3]).sum() < 1e-6 * budget[0, 0], f'{abs(budget[:, 3]).sum():.1e} kg unaccounted for in {budget[0, 0]:.0f} kg suspended'))
    passed.append(check('bed ledger', abs(ledger - moved) < .02 * abs(moved) and moved < 0, f'maps {ledger:.3f} kg, solver {moved:.3f} kg'))

    lower, upper = v.Gate(-15., kind='lift', thickness=1.6), 15.
    for kind in v.GATES:
        gates = lower, v.Gate(upper, kind=kind, thickness=1.6, opening=((0., 0.), (8., 0.), (14., 1.)))
        lock = v.Lock(length=30, width=10, floor=-3., top=1.5, gates=gates, levels=(0., 0., .5), duration=16.)
        case = v.Case(speed=0., width=18, depth=3, cell=.8, cell_y=.6, cell_z=.12, domain=(-40., 40.), lock=lock,
                      hull=v.Hull(kind='none', draft=1.5, freeboard=1.))
        folder = v.build(case, work / f'lock-{kind}')
        v.solve(case, folder, case.duration)
        h = v.lock_history(folder)
        flow, shut = -2 * h['gates'][1]['flow'], h['time'] < 8
        # Leak from the rise of the chamber: flow beside a gate also counts waves in the pool.
        leak, passed_on = 300 * abs(h['chamber'][shut][-1] - h['chamber'][0]) / h['time'][shut][-1], flow[-1]
        passed.append(check(f'{kind} gate', leak < .02 * passed_on and passed_on > 3, f'{leak:.3f} m3/s shut, {passed_on:.1f} m3/s just after opening'))
    # A moored vessel must rise with the chamber.
    gates = v.Gate(-20., thickness=2.), v.Gate(20., thickness=2., opening=((0., 0.), (3., 0.), (30., 1.)))
    lock = v.Lock(length=40, width=10, floor=-3.5, top=1.6, gates=gates, levels=(0., 0., .36), duration=60.)
    case = v.Case(speed=0., width=18, depth=3.5, cell=1., cell_y=.7, cell_z=.12, domain=(-50., 50.), lock=lock, rise=True,
                  hull=v.Hull(kind='barge', length=14, beam=5, draft=1.2, freeboard=1.2))
    folder = v.build(case, work / 'rise')
    v.solve(case, folder, case.duration)
    t, up, trim, lift = v.rise_history(folder); h = v.lock_history(folder)
    level = np.interp(t - 7, h['time'], h['chamber'])                # the hull follows about seven seconds behind
    late = t > 25
    passed.append(check('vessel rises', abs(up - level)[late].mean() < .06 and abs(up[-1] - .36) < .04,
                        f'ends {up[-1]:.3f} m up for a 0.36 m lift; follows the chamber within {abs(up - level)[late].mean():.3f} m on average'))
    # Salt water slides under fresh at about half sqrt(g' h), and none is lost.
    gates = v.Gate(-20., kind='lift', thickness=1.6), v.Gate(0., kind='lift', thickness=1.6, opening=((0., 0.), (1., 0.), (4., 1.)))
    lock = v.Lock(length=40, width=8, floor=-3., top=1., gates=gates, duration=40., frames=5.)
    case = v.Case(speed=0., width=14, depth=3, cell=.8, cell_y=1., cell_z=.12, domain=(-45., 45.), lock=lock, salt=v.Salt(ahead=25.),
                  hull=v.Hull(kind='none', draft=1.5, freeboard=1.))
    folder = work / 'salt'; folder.mkdir(exist_ok=True); (folder / 'salt.npz').unlink(missing_ok=True)
    v.solve(case, v.build(case, folder / 'passage'), case.duration)
    d = v.salt_slices(case, folder); low = d['salt'][:, :, np.argmin(abs(d['z'] + 2.8))]
    nose = np.array([d['x'][row > 5].min() for row in low]); use = (d['times'] >= 10) & (nose > -17)
    speed = -np.polyfit(d['times'][use], nose[use], 1)[0] / (v.G * case.salt.contraction * 25 * 3) ** .5
    passed.append(check('salt wedge', .36 < speed < .5, f"front at {speed:.2f} sqrt(g'h); ideal 0.50"))
    b = np.loadtxt(next((folder / 'passage/postProcessing/salt').glob('*/salt.dat')))
    passed.append(check('salt budget', abs((b[-1, 1] - b[0, 1]) - (b[-1, 2] - b[0, 2])) < 1e-3 * b[0, 1] and b[:, 4].max() < 25.5,
                        f'{b[-1, 1] - b[0, 1] - b[-1, 2] + b[0, 2]:+.1f} kg unaccounted for in {b[0, 1]:.0f} kg; highest salinity {b[:, 4].max():.2f}'))
    # The end ahead rises 0.15 m after a quiet spell; the open chamber must follow, the shut pool astern must not.
    gates = v.Gate(-15., kind='lift', thickness=1.6), v.Gate(15., kind='lift', thickness=1.6, opening=((0., 1.),))
    lock = v.Lock(length=30, width=10, floor=-3., top=1.5, gates=gates, levels=(0., .2, .2), duration=90.)
    case = v.Case(speed=0., width=18, depth=3, cell=.8, cell_y=.6, cell_z=.12, domain=(-40., 40.), lock=lock,
                  tide_ahead=((0., 0.), (20., 0.), (50., .15)), hull=v.Hull(kind='none', draft=1.5, freeboard=1.))
    folder = v.build(case, work / 'tide'); v.solve(case, folder, case.duration)
    h = v.lock_history(folder); quiet, late = h['time'] < 19, h['time'] > 75
    still, rise, astern = np.ptp(h['chamber'][quiet]), h['chamber'][late].mean() - h['chamber'][quiet].mean(), h['gates'][0]['astern']
    passed.append(check('level between mesh lines', still < .02 and abs(h['chamber'][quiet].mean() - .2) < .03, f"chamber at {h['chamber'][quiet].mean():.3f} m for 0.2, moving {100 * still:.1f} cm"))
    passed.append(check('tide at an open end', abs(rise - .15) < .03 and abs(astern[late].mean() - astern[quiet].mean()) < .03, f'chamber follows {rise:.3f} m of a 0.15 m rise; behind the shut gate {astern[late].mean() - astern[quiet].mean():+.3f} m'))

    case = replace(base, speed=1.5, settle=120.)
    folder = v.build(case, work / 'steady'); v.solve(case, folder, case.duration)
    log = (folder / 'log.interFoam').read_text()
    ended = v.forces(folder)[-1, 0]; water = [abs(float(q)) for q in re.findall(r'Max\(alpha.water\) = (\S+)', log)[-200:]]
    passed.append(check('steady stop', 'lift is steady' in log and ended < case.duration and max(water) < 1.05, f'stopped at {ended:.0f} of {case.duration} s; largest water fraction {max(water):.3f}'))
    sys.exit(0 if all(passed) else 1)


if __name__ == '__main__':
    main()
