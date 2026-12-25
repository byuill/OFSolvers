# SPDX-License-Identifier: GPL-3.0-or-later
"""Hindcast a canal's widening, test it on later surveys, then compare futures.

    python canal_hindcast.py wake_library/freshwater-bayou.json --output results/

One unknown, the bank's erodibility (m/yr per W/m), is fitted to the widening up to
the calibration year. Later survey rates are then predicted WITHOUT refitting. The
same is done for several possible causes, so the surveys can rule some out.
See docs/freshwater-bayou.md for data, results and limits.
"""
import argparse
import csv
import json
from dataclasses import replace
from pathlib import Path

import numpy as np

import bank_erosion as be

CAUSES = {'wakes': (1, 0, 0), 'wakes + wind waves': (1, 0, 1), 'drawdown': (0, 1, 0), 'wakes + drawdown': (1, 1, 0), 'wind waves': (0, 0, 1)}
SOIL = be.Soil(1., 0., 1.)               # power only; erodibility is fitted here
STEP = .25


def series(points):
    years, values = np.array(points, float).T
    return lambda t: float(np.interp(t, years, values))


class Canal:
    """Bank power as a function of year and width, cached on a width grid."""

    def __init__(self, case, speed=1., wave_height=1., waves=6., wind=1., shelf=1., old_speeds=False):
        self.case, self.grid = case, np.geomspace(45, 700, 24)
        self.traffic, self.banks = series(case['traffic']['points']), series(case['eroding_banks']['points'])
        self.sections = sorted(case['sections'], key=lambda s: s['from'])
        shares = sum(v['share'] for v in case['fleet'])
        be.require(abs(shares - 1) < 1e-6, f'Fleet shares add to {shares:g}, not 1')
        self.wind = np.array([be.wind_power(w, case['wind']['mean_speed'] * wind) for w in self.grid])
        self.tables = []
        for section in self.sections:
            # old_speeds: vessels keep the pace the first section allowed.
            pace = self.sections[0]['depth'] / section['depth'] if old_speeds else 1.
            rows = []
            for width in self.grid:
                slope = max(0., (case['start']['width'] - section['bottom_width']) / 2 / self.sections[0]['depth'])
                cut = min(section['bottom_width'] + 2 * slope * section['depth'], width)
                bottom_slope = min(slope, .49 * cut / section['depth'])
                channel = be.Channel(width, section['depth'], bottom_slope, cut, min(case['shelf_depth']['value'] * shelf, .9 * section['depth']))
                rows.append(np.sum([self.one(channel, v, speed, wave_height, waves, pace) for v in case['fleet']], axis=0))
            self.tables.append(np.array(rows))

    @staticmethod
    def one(channel, item, speed, wave_height, waves, pace):
        known = {k: item[k] for k in ('name', 'length', 'beam', 'draft', 'block')}
        vessel = be.Vessel(**known, speed=item['speed'] * speed)
        # Hulls this size cannot outrun the channel's limit speed.
        top = be.limit_speed(vessel.beam * vessel.draft / (channel.area * pace), channel.mean_depth * pace)
        r = be.passage(channel, replace(vessel, speed=min(vessel.speed, .9 * top)), SOIL, waves, wave_height)
        return np.array([r['energy'], r['drawdown_energy']]) * item['share'] / be.YEAR

    def power(self, year, width, traffic=1.):
        """(short wakes, drawdown, wind waves) in W/m of bank."""
        table = self.tables[max(0, sum(s['from'] <= year for s in self.sections) - 1)]
        at = lambda column: np.interp(width, self.grid, column)
        passages = self.traffic(year) * traffic
        return np.array([at(table[:, 0]) * passages, at(table[:, 1]) * passages, at(self.wind)])

    def march(self, erodibility, cause, start, width, end, traffic=lambda t: 1.):
        years, widths = [start], [width]
        while years[-1] < end - 1e-9:
            t, w = years[-1], widths[-1]
            dt = min(STEP, end - t)
            rate = erodibility * float(np.dot(cause, self.power(t, w, traffic(t))))
            years.append(t + dt)
            widths.append(w + self.banks(t) * rate * dt)
        return np.array(years), np.array(widths)

    def fit(self, cause, width):
        s, target = self.case['start'], self.case['calibrate']
        low, high = 1e-5, 1e5
        for _ in range(60):
            k = (low * high) ** .5
            low, high = (k, high) if self.march(k, cause, s['year'], s['width'], target['year'])[1][-1] < width else (low, k)
        return k

    def rate(self, k, cause, years, widths, start, end):
        """Mean retreat of one bank between two dates."""
        t = np.arange(start, end, STEP)
        return float(np.mean([k * np.dot(cause, self.power(x, np.interp(x, years, widths))) for x in t]))


def hindcast(canal, cause, width):
    k = canal.fit(cause, width)
    s, case = canal.case['start'], canal.case
    end = max(c['to'] for c in case['checks'])
    years, widths = canal.march(k, cause, s['year'], s['width'], end)
    return k, years, widths, [canal.rate(k, cause, years, widths, c['from'], c['to']) for c in case['checks']]


def draw(case, rng):
    """One random version of the uncertain inputs, before calibration."""
    s = case['spread']
    log = lambda key: float(np.exp(rng.normal(0, s.get(key, 0))))
    varied = json.loads(json.dumps(case))
    points = varied['traffic']['points']
    level, shift = log('traffic'), rng.uniform(-2, 2) * s.get('decline_years', 0)
    # Early traffic and the start of the fall are uncertain; today's count is not.
    varied['traffic']['points'] = [[y if i in (0, len(points) - 1) else y + shift, n if i == len(points) - 1 else n * level]
                                   for i, (y, n) in enumerate(points)]
    canal = Canal(varied, max(.6, 1 + rng.normal(0, s.get('speed', 0))), log('wave_height'), max(1, 6 * log('waves')),
                  max(.5, 1 + rng.normal(0, s.get('wind', 0))), log('shelf'))
    return canal, case['calibrate']['width'] * max(.7, 1 + rng.normal(0, s.get('width', 0)))


def scenarios(case):
    """name -> (case, traffic multiplier, vessels keep their old pace)."""
    copy = lambda: json.loads(json.dumps(case))
    shallow, slower, six = copy(), copy(), copy()
    shallow['sections'] = shallow['sections'][:1]
    for v, w in zip(slower['fleet'], six['fleet']):
        v['speed'] *= .8
        w['speed'] = min(w['speed'], 6 * .514444)
    points = case['traffic']['points']
    busy = max(n for _, n in points) / points[-1][1]
    return {"Today's traffic, vessels at their old speeds": (case, 1., True), "Today's traffic, vessels speed up in deeper water": (case, 1., False),
            'Channel never deepened': (shallow, 1., False), f'Traffic back to {max(n for _, n in points):,.0f} a year': (case, busy, True),
            'Intended speeds cut 20%': (slower, 1., True), '6-knot limit': (six, 1., True)}


def forecast(case, k, cause, width, year):
    """Retreat of one unprotected bank from `year` to the forecast end."""
    out = {}
    for name, (variant, factor, old) in scenarios(case).items():
        canal = Canal(variant, old_speeds=old)
        widths = canal.march(k, cause, year, width, case['forecast']['until'], lambda t: factor)[1]
        out[name] = float(widths[-1] - widths[0]) / canal.banks(year)
    return out


def use_passages(case, path):
    """Replace the assumed fleet with the mix, sizes and speeds seen by AIS."""
    with open(path, newline='') as f:
        rows = list(csv.DictReader(f))
    be.require(rows, 'The passage file is empty')
    fleet = []
    for kind in sorted({r['group'] for r in rows}):
        some = [r for r in rows if r['group'] == kind]
        middle = lambda key: float(np.median([float(r[key]) for r in some]))
        fleet.append(dict(name=kind, share=len(some) / len(rows), length=middle('length_m'), beam=middle('beam_m'), draft=middle('draft_m'),
                          block=middle('block'), speed=max(middle('speed_m_s'), .5), evidence=f'AIS, {len(some)} passages'))
    return {**case, 'fleet': fleet}


def run(case, samples=200, seed=1):
    best, results = Canal(case), {}
    rng = np.random.default_rng(seed)
    varied = [draw(case, rng) for _ in range(samples)]
    for name, cause in CAUSES.items():
        k, years, widths, rates = hindcast(best, cause, case['calibrate']['width'])
        spread = np.array([hindcast(c, cause, w)[3] for c, w in varied])
        bounds = np.percentile(spread, [5, 95], axis=0).T
        checks = [dict(name=c['name'], observed=[c['low'], c['best'], c['high']], predicted=r, bounds=b.tolist(), ratio=r / c['best'],
                       within_factor_2=.5 <= r / c['best'] <= 2) for c, r, b in zip(case['checks'], rates, bounds)]
        results[name] = dict(erodibility=k, years=years, widths=widths, checks=checks)
    return best, results


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('case', type=Path)
    parser.add_argument('--output', type=Path, help='folder for results.json, width.csv and a figure')
    parser.add_argument('--samples', type=int, default=200)
    parser.add_argument('--passages', help='CSV from ais_passages.py; replaces the assumed fleet')
    args = parser.parse_args()
    case = json.loads(args.case.read_text())
    try:
        if args.passages:
            case = use_passages(case, args.passages)
        canal, results = run(case, args.samples)
    except (ValueError, KeyError, OSError) as error:
        parser.error(str(error))
    print(f"{case['site']}\nPower at the bank, W/m          wakes  drawdown  wind waves")
    for year, width in ((case['start']['year'], case['start']['width']), (case['calibrate']['year'], case['calibrate']['width']), (2024, case['calibrate']['width'])):
        print(f'  {year}, {width:g} m wide' + ' ' * 9 + '{:8.3f}{:10.3f}{:12.3f}'.format(*canal.power(year, width)))
    print(f"\nFitted to {case['calibrate']['width']} m by {case['calibrate']['year']}; later rates are predictions (m/yr, 5-95% bounds)")
    for name, r in results.items():
        cells = '   '.join(f"{c['predicted']:.2f} [{c['bounds'][0]:.2f}-{c['bounds'][1]:.2f}] vs {c['observed'][1]:.2f}" for c in r['checks'])
        print(f"  {name:<20} erodibility {r['erodibility']:<8.3g} {cells}")
    year, length = case['traffic']['points'][-1][0], case['forecast']['bank_length']
    alive = [n for n, r in results.items() if all(c['within_factor_2'] for c in r['checks'])]
    print(f"\nCauses within a factor of 2 of every survey: {', '.join(alive) or 'none'}")
    futures = {}
    for name in alive:
        r = results[name]
        _, widths = canal.march(r['erodibility'], CAUSES[name], r['years'][-1], r['widths'][-1], year)
        futures[name] = dict(width_now=float(widths[-1]), retreat_m=forecast(case, r['erodibility'], CAUSES[name], widths[-1], year))
    if futures:
        print(f"Retreat of one unprotected bank {year:g}-{case['forecast']['until']}, m (ha over {length:,.0f} m)")
        print(' ' * 52 + ''.join(f'{n:>22}' for n in alive))
        for scenario in next(iter(futures.values()))['retreat_m']:
            print(f'  {scenario:<50}' + ''.join(f"{f['retreat_m'][scenario]:12.1f} ({f['retreat_m'][scenario] * length / 1e4:5.1f} ha)" for f in futures.values()))
    if args.output:
        args.output.mkdir(parents=True, exist_ok=True)
        plain = {n: dict(erodibility=x['erodibility'], checks=x['checks']) for n, x in results.items()}
        (args.output / 'results.json').write_text(json.dumps(dict(case=str(args.case), causes=plain, forecast=futures), indent=1) + '\n')
        with open(args.output / 'width.csv', 'w', newline='') as f:
            w = csv.writer(f)
            w.writerow(['year', *results])
            for i, t in enumerate(next(iter(results.values()))['years']):
                w.writerow([f'{t:.2f}', *(f"{x['widths'][i]:.1f}" for x in results.values())])
        figure(case, results, alive, args.output / 'hindcast.png')


def figure(case, results, alive, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 13, 'axes.spines.top': False, 'axes.spines.right': False})
    fig, (a, b) = plt.subplots(2, 1, figsize=(8, 9), constrained_layout=True)
    colors = dict(zip(results, ('#0072B2', '#D55E00', '#009E73', '#CC79A7', '#999999')))
    seen = []
    for name, r in results.items():
        ok = name in alive
        a.plot(r['years'], r['widths'], color=colors[name], lw=3 if ok else 1.8, ls='-' if ok else '--', label=name + ('' if ok else ' (ruled out)'))
    s, c = case['start'], case['calibrate']
    a.plot([s['year'], c['year']], [s['width'], c['width']], 'ko', ms=9, label='reported width (used to fit)')
    a.set_ylim(0, 420); a.set_ylabel('Bank-to-bank width (m)'); a.set_title('Every cause can fit 1967-1990. They part ways afterwards.', loc='left'); a.legend(frameon=False, fontsize=11, loc='upper left')
    n = len(results)
    for i, check in enumerate(case['checks']):
        b.fill_between([i - .42, i + .42], check['low'], check['high'], color='#bbbbbb', alpha=.6, label='survey range' if not i else None)
        b.plot([i - .42, i + .42], [check['best']] * 2, 'k', lw=2, label='survey best value' if not i else None)
        for j, (name, r) in enumerate(results.items()):
            q, x = r['checks'][i], i + (j - (n - 1) / 2) * .15
            b.errorbar(x, q['predicted'], [[max(q['predicted'] - q['bounds'][0], 0)], [max(q['bounds'][1] - q['predicted'], 0)]], fmt='o', color=colors[name], ms=8, capsize=4)
    b.set_xticks(range(len(case['checks'])), [f"{c['name']}\n{int(c['from'])}-{int(c['to'])}" for c in case['checks']])
    b.set_ylim(0, 12); b.set_ylabel('Retreat of one bank (m per year)'); b.set_title('Predicted rates against surveys not used in the fit', loc='left'); b.legend(frameon=False, fontsize=11)
    fig.savefig(path, dpi=110)


if __name__ == '__main__':
    main()
