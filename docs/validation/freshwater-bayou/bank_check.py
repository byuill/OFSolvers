# SPDX-License-Identifier: GPL-3.0-or-later
"""Bank retreat in the 1967 canal from 3D vessel passages and published marsh soil, against surveys.

    python docs/validation/freshwater-bayou/bank_check.py WORK_FOLDER

Four 3D runs (about 12 minutes on two cores), then a year of bank wear. Nothing is fitted."""
import json
import sys
from dataclasses import asdict, replace
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]; sys.path.insert(0, str(ROOT))
import bank_stability as bs
import vessel_case as vc

SITE = json.loads((ROOT / 'wake_library/freshwater-bayou.json').read_text())
HULLS = dict(zip([f['name'] for f in SITE['fleet']], ('workboat', 'workboat', 'barge', 'workboat')))
SLOPE = 2.03                                                        # joins the reported 38 m bottom and 53 m top


def vessel(f):
    hull = vc.Hull(kind=HULLS[f['name']], length=f['length'], beam=f['beam'], draft=f['draft'], freeboard=1.5)
    case = vc.Case(width=53., depth=3.7, side_slope=SLOPE, speed=1., hull=hull, cell=max(.6, round(f['length'] / 50, 2)), cell_y=.8, cell_z=.12)
    limit = float(case.theory(f['block'])['limit_speed'])           # what the canal allows; vessels are assumed to keep to 80%
    return replace(case, speed=round(.8 * min(limit, f['speed'] / .8), 2))


def main(work):
    work = Path(work).resolve(); runs = []; a_day = SITE['traffic']['points'][0][1] / 365.25
    for f in SITE['fleet']:
        folder = work / f['name'].split()[0].split('/')[0].lower(); runs.append((str(folder), a_day * f['share']))
        case = vessel(f)
        if not (folder / 'attitudes.json').is_file():
            vc.run(case, folder)
        r = vc.report(folder); print(f"{f['name']}: {case.speed} m/s, water falls {100 * r['fall_at_bank']:.0f} cm at the bank", flush=True)
    soil = dict(asdict(bs.SOILS['Chenier Plain marsh']), thickness=5.)
    bank = dict(face=[[26.5 - 3.7 * SLOPE, -3.7], [26.5, 0.], [26.5 + .6 * SLOPE, .6]], soils=[soil], suction=0., curved=False)
    (work / 'bank-case.json').write_text(json.dumps(dict(bank=bank, water=dict(source='fleet', runs=runs), repeats=60, each=66.), indent=1))
    result = bs.run(work / 'bank-case.json', work / 'bank-results')
    print(f"Model {bs.edge_rate(result):.1f} m a year above water; surveys 2.0 to 3.8.")


if __name__ == '__main__':
    main(sys.argv[1])
