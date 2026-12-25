# SPDX-License-Identifier: GPL-3.0-or-later
"""Cases for a loose riprap patch: settle it dry, then expose it to rising flow.

    python riprap_case.py settle MODEL CASE            # contained drop, HFDIBDEMFoam
    python riprap_case.py settle MODEL CASE --from OLD # slump after removing the sides
    python riprap_case.py flow   MODEL CASE --from OLD # interHFDIBFoam, SST-DDES

MODEL is a folder written by rock_models.py. x is downstream and z is up, in metres.
"""
import argparse
import json
import shutil
from dataclasses import asdict, dataclass, fields
from pathlib import Path

import numpy as np

from rock_models import read_stl, require


@dataclass
class Settings:
    length: float = .66
    height: float = .20
    depth: float = .12
    cell: float = .004
    # Still water, start_speed at start_time, then end_speed at ramp_time.
    # An impulsive start would throw the rocks downstream.
    start_speed: float = .3
    start_time: float = .3
    end_speed: float = 1.3
    ramp_time: float = 1.3
    end_time: float = 1.5
    write_interval: float = .02
    young: float = 5e7
    friction: float = .6
    restitution: float = .3
    dem_step: float = .5            # fraction of the estimated stable contact step
    contact_level: int = 1          # overlap subdivision; each level costs about 8x
    turbulence: str = 'kOmegaSSTDDES'
    ranks: int = 2


def foam(name, body, cls='dictionary'):
    return f'FoamFile {{ version 2.0; format ascii; class {cls}; object {name}; }}\n{body}\n'


def field(name, dims, value, patches, cls='volScalarField'):
    body = '\n'.join(f'    {k} {{ {v} }}' for k, v in patches.items())
    return foam(name, f'dimensions {dims};\ninternalField uniform {value};\nboundaryField\n{{\n{body}\n}}', cls)


def write(case, files):
    for path, text in files.items():
        (case / path).parent.mkdir(parents=True, exist_ok=True)
        (case / path).write_text(text)


def body_dictionary(names, density, planes, s):
    """HFDIBDEMDict; `planes` maps a name to (outward normal, point)."""
    walls = '\n'.join(f'        {k} {{ material wall; nVec ({n[0]} {n[1]} {n[2]}); planePoint ({p[0]} {p[1]} {p[2]}); }}'
                      for k, (n, p) in planes.items())
    material = f'Y {s.young:g}; nu 0.25; mu {s.friction}; adhN 0; eps {s.restitution};'
    rocks = '\n'.join(f'''{n}
{{
    fullyCoupledBody;
    rho rho [1 -3 0 0 0 0 0] {density};
    U {{ BC noSlip; }}
    material particle;
    bodyGeom convex;
    updateTorque true;
    sdBasedLambda false;
    interfaceSpan 1.0;
    startSynced false;
    refineBuffers 0;
    timesToSetStatic -1;
    bodyAddition {{ addModel once; onceCoeffs {{}} }}
}}''' for n in names)
    return foam('HFDIBDEMDict', f'''bodyNames ( {' '.join(names)} );
interpolationSchemes {{ U cell; }}
surfaceThreshold 1e-4;
nDragForceSmoothingIterations 0;
nDirectForcingIterations 3;
immersedUTolerance 1e-4;
stepDEM {s.dem_step:g};
adaptiveStepDEM true;
adaptiveStepDEMDict {{ DEMdtEstimator velocityAware; sweepSafetyTrans 1.5; sweepSafetyRot 3.0; minDEMdt 0; maxDEMSubCycles 0; }}
geometricD (1 1 1);
recordSimulation true;
recordFirstTimeStep true;
nSolidsInDomain {len(names)};
outputSetup {{ basic false; iB false; DEM false; addModel false; parallelDEM false; }}
virtualMesh {{ level {s.contact_level}; charCellSize {1.5 * s.cell:g}; recordContact false; }}
DEM
{{
    LcCoeff 4.0;
    materials {{ particle {{ {material} }} wall {{ {material} }} }}
    collisionPatches
    {{
{walls}
    }}
}}
{rocks}''')


def block_mesh(low, high, cells, patches, split=None):
    """One box, or two stacked in z when split = (z, upper cells, expansion)."""
    levels = [low[2], high[2]] if split is None else [low[2], split[0], high[2]]
    points = [(x, y, z) for z in levels for x, y in
              ((low[0], low[1]), (high[0], low[1]), (high[0], high[1]), (low[0], high[1]))]
    blocks, faces = [], {k: [] for k in ('x0', 'x1', 'y0', 'y1', 'z0', 'z1')}
    for k in range(len(levels) - 1):
        a, b = 4 * k, 4 * k + 4
        n, g = (cells[2], 1) if k == 0 else split[1:]
        blocks.append(f'hex ({" ".join(map(str, [*range(a, a+4), *range(b, b+4)]))}) '
                      f'({cells[0]} {cells[1]} {n}) simpleGrading (1 1 {g:g})')
        faces['x0'].append((a, b, b+3, a+3)); faces['x1'].append((a+1, a+2, b+2, b+1))
        faces['y0'].append((a, a+1, b+1, b)); faces['y1'].append((a+3, b+3, b+2, a+2))
    top = 4 * len(levels) - 4
    faces['z0'], faces['z1'] = [(0, 3, 2, 1)], [(top, top+1, top+2, top+3)]
    boundary = '\n'.join(f'    {name} {{ type {kind}; faces ({" ".join("(" + " ".join(map(str, f)) + ")" for s in sides for f in faces[s])}); }}'
                         for name, (kind, sides) in patches.items())
    return foam('blockMeshDict', 'scale 1;\nvertices (' + ' '.join(f'({x:g} {y:g} {z:g})' for x, y, z in points)
                + ');\nblocks\n(\n' + '\n'.join(blocks) + '\n);\nedges ();\nboundary\n(\n' + boundary + '\n);\nmergePatchPairs ();')


SCHEMES = foam('fvSchemes', '''ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default Gauss linear;
    div(rhoPhi,U) Gauss linearUpwind grad(U);
    div(phi,alpha) Gauss vanLeer;
    div(phirb,alpha) Gauss linear;
    div(phi,k) Gauss upwind;
    div(phi,omega) Gauss upwind;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; }''')
SOLUTION = foam('fvSolution', '''solvers
{
    "alpha.water.*"
    {
        nAlphaCorr 2; nAlphaSubCycles 1; cAlpha 1; MULESCorr yes; nLimiterIter 5;
        solver smoothSolver; smoother symGaussSeidel; tolerance 1e-9; relTol 0;
    }
    "(p_rgh|pcorr|p)"
    { solver PCG; preconditioner { preconditioner GAMG; smoother DICGaussSeidel; tolerance 1e-6; relTol 0; nVcycles 1; }
      tolerance 1e-6; relTol 0.02; maxIter 100; }
    "(p_rgh|pcorr|p)Final" { $p_rgh; tolerance 1e-7; relTol 0; }
    "(U|k|omega).*" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0; }
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 1; nCorrectors 3; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
relaxationFactors { equations { ".*" 1; } }''')


def control(solver, end, dt, interval, adjust, courant=.4):
    return foam('controlDict', f'''application {solver};
startFrom latestTime; startTime 0; stopAt endTime; endTime {end:g}; deltaT {dt:g};
writeControl adjustableRunTime; writeInterval {interval:g}; purgeWrite 0;
writeFormat ascii; writePrecision 6; writeCompression off; timeFormat general; timePrecision 8;
runTimeModifiable yes; adjustTimeStep {adjust}; maxCo {courant}; maxAlphaCo {courant}; maxDeltaT 0.001;''')


def common(s):
    return {'constant/dynamicMeshDict': foam('dynamicMeshDict', 'dynamicFvMesh staticFvMesh;'),
            'constant/g': foam('g', 'dimensions [0 1 -2 0 0 0 0];\nvalue (0 0 -9.81);', 'uniformDimensionedVectorField'),
            'system/fvSchemes': SCHEMES, 'system/fvSolution': SOLUTION,
            'system/decomposeParDict': foam('decomposeParDict', f'numberOfSubdomains {s.ranks};\nmethod simple;\nsimpleCoeffs {{ n ({s.ranks} 1 1); delta 0.001; }}')}


def shapes(model, previous):
    """Rock STLs from the generator, or as left by a finished dry run."""
    folder = Path(model) / 'shapes'
    if previous:
        states = [p for p in (Path(previous) / 'bodiesInfo').iterdir() if (p / 'stlFiles').is_dir()]
        require(states, 'The earlier case has no saved rock positions')
        folder = max(states, key=lambda p: float(p.name)) / 'stlFiles'
    return folder


def body_files(case):
    """Saved states of a case: [(time, folder of STLs)]."""
    return sorted(((float(p.name), p / 'stlFiles') for p in (Path(case) / 'bodiesInfo').iterdir()
                   if (p / 'stlFiles').is_dir()), key=lambda x: x[0])


def prepare(case, model, previous):
    case, model = Path(case), Path(model)
    require(not case.exists() or not any(case.iterdir()), 'Choose a new or empty case folder')
    manifest = json.loads((model / 'rock-model.json').read_text())
    names = [b['name'] for b in manifest['bodies'] if b['loose']]
    source, target = shapes(model, previous), case / 'constant/triSurface'
    target.mkdir(parents=True)
    for k, name in enumerate(names):
        # The library numbers saved surfaces in bodyNames order.
        shutil.copyfile(source / (f'{k}.stl' if previous else f'{name}.stl'), target / f'{name}.stl')
    shutil.copyfile(model / 'rock-model.json', case / 'rock-model.json')
    return case, manifest, names


def settle_case(case, model, previous=None, settings=Settings()):
    s = settings
    case, manifest, names = prepare(case, model, previous)
    x0, x1, y0, y1 = manifest['recipe']['patch']
    if previous:                                  # sides removed: let the edges slump
        x0, x1 = max(0., x0 - .1), x1 + .1
    top = max(read_stl(case / 'constant/triSurface' / f'{n}.stl')[..., 2].max() for n in names) + .02
    planes = dict(bed=((0, 0, -1), (0, 0, 0)), west=((-1, 0, 0), (x0, 0, 0)), east=((1, 0, 0), (x1, 0, 0)),
                  south=((0, -1, 0), (0, y0, 0)), north=((0, 1, 0), (0, y1, 0)))
    h = 2 * s.cell
    cells = [max(2, round(n / h)) for n in (x1 - x0, y1 - y0, top)]
    walls = {'walls': 'type fixedValue; value uniform (0 0 0);'}
    zero = {'walls': 'type zeroGradient;'}
    write(case, {**common(s),
                 'constant/HFDIBDEMDict': body_dictionary(names, manifest['recipe']['density'], planes, s),
                 'constant/transportProperties': foam('transportProperties', 'transportModel Newtonian;\nnu 1e-6;'),
                 'constant/turbulenceProperties': foam('turbulenceProperties', 'simulationType laminar;'),
                 'system/blockMeshDict': block_mesh((x0, y0, 0), (x1, y1, top), cells,
                                                    {'walls': ('wall', ('x0', 'x1', 'y0', 'y1', 'z0', 'z1'))}),
                 'system/controlDict': control('HFDIBDEMFoam', .3 if previous else .6, 5e-4, .02, 'no'),
                 '0/U': field('U', '[0 1 -1 0 0 0 0]', '(0 0 0)', walls, 'volVectorField'),
                 '0/p': field('p', '[0 2 -2 0 0 0 0]', 0, zero),
                 '0/f': field('f', '[0 1 -2 0 0 0 0]', '(0 0 0)', zero, 'volVectorField'),
                 '0/lambda': field('lambda', '[0 0 0 0 0 0 0]', 0, zero)})
    return case


def flow_case(case, model, previous, settings=Settings()):
    s = settings
    require(0 < s.depth < s.height and s.cell > 0 and s.end_speed >= s.start_speed > 0
            and 0 < s.start_time < s.ramp_time <= s.end_time, 'Check depth, height, cell size, speeds and times')
    case, manifest, names = prepare(case, model, previous)
    _, _, y0, y1 = manifest['recipe']['patch']
    top = max(read_stl(case / 'constant/triSurface' / f'{n}.stl')[..., 2].max() for n in names)
    # Cubic cells through the patch and one cell size above it, stretched above that.
    fine = max(2, int(np.ceil((top + 2 * s.cell) / s.cell)))
    zfine = fine * s.cell
    require(zfine < s.depth, 'The patch reaches the water surface')
    growth, upper = 1.8, max(4, round((s.height - zfine) / (s.cell * 1.38)))
    planes = dict(bed=((0, 0, -1), (0, 0, 0)), south=((0, -1, 0), (0, y0, 0)), north=((0, 1, 0), (0, y1, 0)))
    speed, end = f'({s.start_speed:g} 0 0)', f'({s.end_speed:g} 0 0)'
    k = 1.5 * (.05 * s.end_speed) ** 2
    omega = k ** .5 / (.09 ** .25 * .07 * s.depth)
    scalar = lambda v: dict(inlet=f'type fixedValue; value uniform {v:.4g};',
                            outlet=f'type inletOutlet; inletValue uniform {v:.4g}; value uniform {v:.4g};',
                            sides='type zeroGradient;',
                            top=f'type inletOutlet; inletValue uniform {v:.4g}; value uniform {v:.4g};')
    zero = {p: 'type zeroGradient;' for p in ('inlet', 'outlet', 'bed', 'sides', 'top')}
    simulation = ('simulationType RAS;\nRAS { RASModel kOmegaSST; turbulence on; printCoeffs on; }' if s.turbulence == 'kOmegaSST' else
                  f'simulationType LES;\nLES {{ LESModel {s.turbulence}; turbulence on; printCoeffs on; delta cubeRootVol; cubeRootVolCoeffs {{ deltaCoeff 1; }} }}')
    write(case, {**common(s),
                 'constant/HFDIBDEMDict': body_dictionary(names, manifest['recipe']['density'], planes, s),
                 'constant/hRef': foam('hRef', f'dimensions [0 1 0 0 0 0 0];\nvalue {s.depth:g};', 'uniformDimensionedScalarField'),
                 'constant/transportProperties': foam('transportProperties', '''phases (water air);
water { transportModel Newtonian; nu 1e-6; rho 1000; }
air { transportModel Newtonian; nu 1.48e-5; rho 1; }
sigma 0.07;'''),
                 'constant/turbulenceProperties': foam('turbulenceProperties', simulation),
                 'system/blockMeshDict': block_mesh((0, y0, 0), (s.length, y1, s.height),
                                                    (round(s.length / s.cell), round((y1 - y0) / s.cell), fine),
                                                    dict(inlet=('patch', ('x0',)), outlet=('patch', ('x1',)), bed=('wall', ('z0',)),
                                                         sides=('patch', ('y0', 'y1')), top=('patch', ('z1',))), (zfine, upper, growth)),
                 'system/setFieldsDict': foam('setFieldsDict', f'''defaultFieldValues ( volScalarFieldValue alpha.water 0 );
regions ( boxToCell {{ box (-1 -1 -1) (10 10 {s.depth:g}); fieldValues ( volScalarFieldValue alpha.water 1 ); }} );'''),
                 'system/fvOptions': foam('fvOptions', ''),
                 'system/controlDict': control('interHFDIBFoam', s.end_time, 1e-4, s.write_interval, 'yes'),
                 '0/U': field('U', '[0 1 -1 0 0 0 0]', '(0 0 0)', dict(
                     inlet=f'type uniformFixedValue; uniformValue table ((0 (0 0 0)) ({s.start_time:g} {speed}) ({s.ramp_time:g} {end}) (1e3 {end})); value uniform (0 0 0);',
                     outlet='type inletOutlet; inletValue uniform (0 0 0); value uniform (0 0 0);', bed='type noSlip;',
                     sides='type slip;', top='type pressureInletOutletVelocity; value uniform (0 0 0);'), 'volVectorField'),
                 '0/alpha.water': field('alpha.water', '[0 0 0 0 0 0 0]', 0, {**zero,
                     'inlet': f'type fixedProfile; profile table ((0 1) ({s.depth:g} 1) ({s.depth*1.0001:g} 0) (1e3 0)); direction (0 0 1); origin 0; value uniform 0;',
                     'outlet': 'type inletOutlet; inletValue uniform 0; value uniform 0;',
                     'top': 'type inletOutlet; inletValue uniform 0; value uniform 0;'}),
                 '0/p_rgh': field('p_rgh', '[1 -1 -2 0 0 0 0]', 0, dict(
                     outlet='type fixedValue; value uniform 0;', top='type totalPressure; p0 uniform 0; value uniform 0;',
                     **{p: 'type fixedFluxPressure; value uniform 0;' for p in ('inlet', 'bed', 'sides')})),
                 '0/k': field('k', '[0 2 -2 0 0 0 0]', f'{k:.4g}', {**scalar(k), 'bed': f'type kqRWallFunction; value uniform {k:.4g};'}),
                 '0/omega': field('omega', '[0 0 -1 0 0 0 0]', f'{omega:.4g}', {**scalar(omega), 'bed': f'type omegaWallFunction; value uniform {omega:.4g};'}),
                 '0/nut': field('nut', '[0 2 -1 0 0 0 0]', 0, {**{p: 'type calculated; value uniform 0;' for p in ('inlet', 'outlet', 'sides', 'top')},
                                                             'bed': 'type nutkWallFunction; value uniform 0;'}),
                 '0/f': field('f', '[1 -2 -2 0 0 0 0]', '(0 0 0)', zero, 'volVectorField'),
                 '0/lambda': field('lambda', '[0 0 0 0 0 0 0]', 0, zero),
                 'riprap-case.json': json.dumps(asdict(s), indent=1) + '\n'})
    return case


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('stage', choices=('settle', 'flow'))
    parser.add_argument('model')
    parser.add_argument('case')
    parser.add_argument('--from', dest='previous', help='finished dry case that supplies rock positions')
    for f in fields(Settings):
        parser.add_argument('--' + f.name.replace('_', '-'), type=f.type if callable(f.type) else str, default=f.default)
    args = parser.parse_args()
    settings = Settings(**{f.name: getattr(args, f.name) for f in fields(Settings)})
    try:
        if args.stage == 'flow':
            require(args.previous, 'flow needs --from a settled case')
            flow_case(args.case, args.model, args.previous, settings)
        else:
            settle_case(args.case, args.model, args.previous, settings)
    except (ValueError, OSError) as error:
        parser.error(str(error))


if __name__ == '__main__':
    main()
