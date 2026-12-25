# SPDX-License-Identifier: GPL-3.0-or-later
"""Count vessel passages through a channel gate from AIS position reports.

    python ais_passages.py AIS_*.csv --gate -92.30,29.75,-92.29,29.75 --output passages.csv

Reads Marine Cadastre style CSV files (column case does not matter). The gate is a
line across the channel, lon1,lat1,lon2,lat2. Speed is over ground, so add or
subtract the current for speed through the water.

AIS misses vessels that carry no transponder, including many small boats. Compare
with a camera count before treating the total as complete.
"""
import argparse
import csv
import math
from datetime import datetime
from pathlib import Path

KNOT = .514444
NAMES = {'mmsi': ('mmsi',), 'time': ('basedatetime', 'base_date_time'), 'lat': ('lat', 'latitude'), 'lon': ('lon', 'longitude'),
         'sog': ('sog',), 'name': ('vesselname', 'vessel_name'), 'type': ('vesseltype', 'vessel_type'),
         'length': ('length',), 'width': ('width',), 'draft': ('draft', 'draught')}
# Fallback length, beam, draft and block coefficient where AIS leaves them blank.
GROUPS = {'tug or tow': ((31, 32, 52), (25, 8, 2.5, .6)), 'fishing': ((30,), (20, 6, 2.2, .5)),
          'passenger or crew': (tuple(range(40, 50)) + tuple(range(60, 70)), (35, 8, 2, .45)),
          'cargo': (tuple(range(70, 80)), (60, 12, 3, .8)), 'tanker': (tuple(range(80, 90)), (60, 12, 3, .85)),
          'pleasure': ((36, 37), (9, 3, .8, .4)), 'other': ((), (20, 6, 1.8, .5))}


def number(text):
    try:
        value = float(text)
    except (TypeError, ValueError):
        return 0.
    return value if math.isfinite(value) else 0.


def group(code):
    return next((name for name, (codes, _) in GROUPS.items() if int(code) in codes), 'other')


def read(paths):
    """Position reports sorted by vessel and time, without duplicates."""
    rows = set()
    for path in paths:
        with open(path, newline='', encoding='utf-8-sig') as f:
            reader = csv.DictReader(f)
            have = {c.lower().strip(): c for c in reader.fieldnames or ()}
            column = {key: next((have[n] for n in names if n in have), None) for key, names in NAMES.items()}
            missing = [k for k in ('mmsi', 'time', 'lat', 'lon', 'sog') if not column[k]]
            if missing:
                raise ValueError(f'{path} lacks AIS columns: {", ".join(missing)}')
            get = lambda r, k: (r[column[k]] or '').strip() if column[k] else ''
            for r in reader:
                when = datetime.fromisoformat(get(r, 'time').replace('Z', ''))
                rows.add((get(r, 'mmsi'), when, number(get(r, 'lon')), number(get(r, 'lat')), number(get(r, 'sog')), get(r, 'name'),
                          number(get(r, 'type')), number(get(r, 'length')), number(get(r, 'width')), number(get(r, 'draft'))))
    return sorted(rows)


def crossing(a, b, gate):
    """Fraction along a-b where it cuts the gate and the sign of travel, or None."""
    x1, y1, x2, y2 = gate
    side = lambda p: (x2 - x1) * (p[1] - y1) - (y2 - y1) * (p[0] - x1)
    s, t = side(a), side(b)
    if (s < 0) == (t < 0):
        return None
    f = s / (s - t)
    x, y = a[0] + f * (b[0] - a[0]), a[1] + f * (b[1] - a[1])
    along = ((x - x1) * (x2 - x1) + (y - y1) * (y2 - y1)) / ((x2 - x1) ** 2 + (y2 - y1) ** 2)
    return (f, 1 if t > s else -1) if 0 <= along <= 1 else None


def passages(rows, gate, max_gap=900., min_speed=.5, repeat=300.):
    """Gate crossings. Reports over max_gap seconds apart are not joined. A second
    crossing within `repeat` seconds is GPS scatter at the gate, not a new trip."""
    found, last = [], {}
    # A vessel often sends its dimensions in only some reports.
    best = {}
    for r in rows:
        old = best.get(r[0], ('', 0, 0, 0, 0))
        best[r[0]] = (r[5] or old[0],) + tuple(new or was for new, was in zip(r[6:], old[1:]))
    for a, b in zip(rows, rows[1:]):
        gap = (b[1] - a[1]).total_seconds()
        if a[0] != b[0] or not 0 < gap <= max_gap:
            continue
        hit = crossing(a[2:4], b[2:4], gate)
        if hit is None:
            continue
        when = a[1] + (b[1] - a[1]) * hit[0]
        speed = ((1 - hit[0]) * a[4] + hit[0] * b[4]) * KNOT
        if speed < min_speed or (a[0] in last and (when - last[a[0]]).total_seconds() < repeat):
            continue
        last[a[0]] = when
        name, code, length, beam, draft = best[a[0]]
        kind = group(code)
        usual = GROUPS[kind][1]
        found.append(dict(mmsi=a[0], name=name, time=when.isoformat(timespec='seconds'), direction=hit[1], group=kind,
                          speed_m_s=round(speed, 2), length_m=length or usual[0], beam_m=beam or usual[1], draft_m=draft or usual[2],
                          block=usual[3], assumed=' '.join(n for n, v in (('length', length), ('beam', beam), ('draft', draft)) if not v)))
    return sorted(found, key=lambda p: p['time'])


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('files', nargs='+', type=Path)
    parser.add_argument('--gate', required=True, help='lon1,lat1,lon2,lat2 (use --gate=-92.3,...)')
    parser.add_argument('--output', default='passages.csv')
    args = parser.parse_args()
    try:
        gate = tuple(float(x) for x in args.gate.split(','))
        if len(gate) != 4 or gate[:2] == gate[2:]:
            raise ValueError('--gate needs two different points: lon1,lat1,lon2,lat2')
        found = passages(read(args.files), gate)
    except (ValueError, OSError) as error:
        parser.error(str(error))
    if not found:
        raise SystemExit('No passages crossed the gate')
    with open(args.output, 'w', newline='') as f:
        writer = csv.DictWriter(f, found[0])
        writer.writeheader()
        writer.writerows(found)
    for kind in GROUPS:
        some = [p for p in found if p['group'] == kind]
        if some:
            print(f'{kind:<20}{len(some):6d} passages, mean {sum(p["speed_m_s"] for p in some) / len(some):.1f} m/s')
    print(f'{sum(bool(p["assumed"]) for p in found)} of {len(found)} passages use an assumed dimension')


if __name__ == '__main__':
    main()
