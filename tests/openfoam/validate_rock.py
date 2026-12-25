#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Native checks for the polyhedral rock solvers. Needs OpenFOAM v1912 activated
and scripts/build-rock-backend.sh completed. Takes a few minutes.

These check that the solvers run and behave sensibly, not that they are accurate.
"""
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from riprap_case import Settings, adopt, body_files, flow_case, settle_case  # noqa: E402
from rock_models import read_stl, write_model  # noqa: E402

RECIPE = dict(kind='riprap', seed=2, density=2650, gradation={'0': .024, '100': .026}, elongation=[.7, .9],
              flatness=[.7, .9], patch=[.06, .12, 0, .06], solid_volume=1.6e-5)


def run(case, *command):
    log = case / f'log.{command[0]}'
    with log.open('w') as output:
        code = subprocess.run(command, cwd=case, stdout=output, stderr=subprocess.STDOUT).returncode
    if code:
        raise SystemExit(f'{command[0]} failed in {case}\n' + log.read_text()[-3000:])
    return log.read_text()


def corners(folder):
    return [read_stl(p) for p in sorted(folder.glob('*.stl'))]


def light_sphere(work):
    """A submerged 250 kg/m3 sphere: explicit force coupling used to diverge."""
    case = work / 'light-sphere'
    shutil.copytree(ROOT / 'docs/validation/rock-dem-feasibility/cases/submerged-sphere', case)
    for path, old, new in (('system/blockMeshDict', r'\(50 60 50\)', '(25 30 25)'), ('system/controlDict', r'endTime +[\d.]+;', 'endTime 0.0108;'),
                           ('constant/HFDIBDEMDict', r'(rho +rho \[[^]]*\]) [\d.]+;', r'\1 250;')):
        text, count = re.subn(old, new, (case / path).read_text())
        assert count == 1, f'{path} changed; update this check'
        (case / path).write_text(text)
    run(case, 'blockMesh')
    run(case, 'setFields')
    log = run(case, 'interHFDIBFoam')
    speed = [float(v) for v in re.findall(r'linear velocity +: \(\S+ (\S+) ', log)]
    assert all(b >= a for a, b in zip(speed[2:], speed[3:])) and .02 < speed[-1] < .106, 'Light sphere did not rise smoothly'
    print(f'PASS light body: stable rise, {speed[-1]:.3f} m/s')


def main():
    work = Path(tempfile.mkdtemp(prefix='ofsolvers-rock-'))
    print('Cases:', work)
    light_sphere(work)
    write_model(work / 'model', RECIPE)
    s = Settings(length=.24, height=.12, depth=.08, cell=.005, start_speed=.2, spinup_time=.03, end_speed=.3,
                 ramp_time=.03, end_time=.03, write_interval=.01, ranks=2)

    dry = settle_case(work / 'dry', work / 'model', settings=s)
    run(dry, 'blockMesh')
    log = run(dry, 'HFDIBDEMFoam')
    assert 'requires a closed' not in log, 'Valid rock surfaces were rejected'
    states = body_files(dry)
    start, end = corners(states[0][1]), corners(states[-1][1])
    assert min(t[..., 2].min() for t in end) > -1.5e-3, 'A rock sank through the bed'
    assert all(b[..., 2].mean() < a[..., 2].mean() + 1e-3 for a, b in zip(start, end)), 'A rock rose while settling'
    for a, b in zip(start, end):                 # rigid motion keeps every edge length
        edge = lambda t: np.linalg.norm(t - np.roll(t, 1, axis=1), axis=2)
        assert np.abs(edge(a) - edge(b)).max() < 1e-5, 'A rock changed shape'
    print('PASS dry settling: closed surfaces, bed contact, rigid motion')

    cases = []
    for name, held in (('spinup', True), ('flow', False)):
        case = flow_case(work / name, work / 'model', dry, s, held)
        run(case, 'blockMesh')
        assert 'Mesh OK' in run(case, 'checkMesh')
        run(case, 'setFields')
        run(case, 'decomposePar')
        if not held:
            adopt(cases[0], case)
        log = run(case, 'mpirun', '--oversubscribe', '-np', '2', 'interHFDIBFoam', '-parallel')
        assert re.search(r'^End$', log, re.M) and 'kOmegaSSTDDES' in log
        cases.append(case)
    held, flow = cases
    still = max(np.abs(b - a).max() for a, b in zip(corners(body_files(held)[0][1]), corners(body_files(held)[-1][1])))
    assert still < 1e-9, 'Held rocks moved during spin-up'
    bounds = [float(x) for x in re.findall(r'M(?:in|ax)\(alpha\.water\) = (\S+)', log)]
    assert min(bounds) > -1e-3 and max(bounds) < 1 + 1e-3, 'Water fraction left its bounds'
    shift = max(np.linalg.norm(b.mean((0, 1)) - a.mean((0, 1))) for a, b in
                zip(corners(body_files(flow)[0][1]), corners(body_files(flow)[-1][1])))
    assert shift < 5e-3, f'Rocks jumped {shift * 1e3:.1f} mm in slow water'
    print(f'PASS spin-up, release and two-rank free-surface DDES flow: bounded water, largest rock shift {shift * 1e3:.2f} mm')
    shutil.rmtree(work)


if __name__ == '__main__':
    main()
