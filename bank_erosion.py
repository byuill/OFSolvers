# SPDX-License-Identifier: GPL-3.0-or-later
"""Screening estimate of vessel wake and bank retreat in narrow channels.

    python bank_erosion.py wake_library/bayou-example.json
    python bank_erosion.py CASE.json --passages passages.csv --years 1   # from ais_passages.py
    python bank_erosion.py CASE.json --observed-retreat 3.8              # calibrate erodibility

Two retreat estimates are kept apart because they rest on different evidence:
  wave power   retreat = marsh_erodibility x yearly mean wave power at the bank
  excess shear  retreat = shear_erodibility x (stress - critical stress) x time
Neither counts drawdown energy, which is reported separately: no measured
erodibility for it was found. Equations, sources and limits: docs/vessel-wake-solver-design.md. SI units.
"""
import argparse
import csv
import json
import math
from dataclasses import dataclass, fields, replace
from pathlib import Path

import numpy as np

RHO, G, YEAR = 1000., 9.81, 365.25 * 86400


def require(ok, message):
    if not ok:
        raise ValueError(message)


@dataclass(frozen=True)
class Channel:
    top_width: float
    depth: float
    side_slope: float = 0.           # horizontal per vertical, both banks
    dredged_top: float = 0.          # width at the surface of the dredged cut; 0 = whole channel
    bench_depth: float = 0.          # depth over the eroded shelf beyond the cut

    def __post_init__(self):
        require(self.top_width > 0 and self.depth > 0 and self.side_slope >= 0, 'Channel width and depth must be positive')
        require(self.cut > 2 * self.side_slope * self.depth, 'Side slopes meet above the bed')
        require(0 <= self.bench_depth < self.depth, 'The shelf must be shallower than the channel')

    @property
    def cut(self):
        return min(self.dredged_top or self.top_width, self.top_width)

    @property
    def area(self):
        return self.depth * (self.cut - self.side_slope * self.depth) + self.bench_depth * (self.top_width - self.cut)

    @property
    def mean_depth(self):
        """Of the dredged cut: a shallow shelf beyond it does not slow vessels."""
        return self.depth * (1 - self.side_slope * self.depth / self.cut)

    @property
    def working_width(self):
        """Width of the channel with this depth that has the full section's area."""
        return self.area / self.mean_depth


@dataclass(frozen=True)
class Vessel:
    name: str
    length: float
    beam: float
    draft: float
    speed: float                     # through the water
    block: float = .6                # displaced volume / (length x beam x draft)
    passages: float = 1.             # per year
    offset: float = 0.               # sailing line from channel centre, towards the bank

    def __post_init__(self):
        require(min(self.length, self.beam, self.draft, self.speed, self.block) > 0 and self.block <= 1
                and self.passages >= 0, f'Check dimensions, speed and passages of {self.name}')

    @property
    def volume(self):
        return self.block * self.length * self.beam * self.draft


@dataclass(frozen=True)
class Soil:
    marsh_erodibility: float         # m/yr per W/m
    shear_erodibility: float         # m/s per Pa
    critical_stress: float           # Pa
    friction: float = .01            # bed friction factor for tau = rho f U^2 / 2
    background_retreat: float = 0.   # m/yr from wind waves, tides, subsidence, ...


def limit_speed(blockage, depth):
    """Schijf (1949) subcritical limit for a hull in a channel."""
    require(0 < blockage < 1, 'The hull does not fit in the channel')
    low, high = 0., 1.
    for _ in range(80):
        f = (low + high) / 2
        low, high = (f, high) if 1 - blockage + f * f / 2 - 1.5 * f ** (2 / 3) > 0 else (low, f)
    return low * math.sqrt(G * depth)


def primary(channel, vessel):
    """Drawdown and return current beside the hull from 1-D continuity and energy."""
    section = vessel.beam * vessel.draft
    require(vessel.draft < channel.depth and vessel.beam < channel.top_width, f'{vessel.name} does not fit in the channel')
    top = limit_speed(section / channel.area, channel.mean_depth)
    speed = min(vessel.speed, .98 * top)        # displacement hulls cannot pass this limit
    residual = lambda z: ((speed * channel.area / (channel.area - section - channel.working_width * z)) ** 2 - speed ** 2) / (2 * G) - z
    low, high = 0., (channel.area - section) / channel.working_width * .999
    # The physical root is the first one; bracket it by marching.
    grid = np.linspace(low, high, 2000)
    values = residual(grid)
    root = np.argmax(values < 0)
    require(values[root] < 0, f'No steady drawdown for {vessel.name}')
    low, high = grid[root - 1], grid[root]
    for _ in range(60):
        middle = (low + high) / 2
        low, high = (middle, high) if residual(middle) > 0 else (low, middle)
    current = speed * channel.area / (channel.area - section - channel.working_width * low) - speed
    return dict(limit_speed=top, near_limit=vessel.speed > .9 * top, drawdown=low, return_current=current)


def wake_height(volume, speed, depth, distance):
    """Largest divergent wake wave, Sorensen and Weggel (1984). Returns (H, in range)."""
    froude = speed / math.sqrt(G * depth)
    f = min(max(froude, .2), .8)
    scale = volume ** (1 / 3)
    d, x = depth / scale, max(distance / scale, 1.)
    beta, delta = (-.225 * f ** -.699, -.118 * f ** -.356) if f < .55 else (-.342, -.146)
    level = math.log10(d)
    alpha = 10 ** (-.6 / f + .75 * f ** -1.125 * level + (2.6531 * f - 1.95) * level ** 2)
    height = scale * alpha * x ** (beta * d ** delta)
    if froude < .2:
        height *= (froude / .2) ** 4            # fades quickly below the fitted range
    return min(height, .6 * depth), .2 <= froude <= .8


def wave_number(period, depth):
    omega = 2 * math.pi / period
    k = omega ** 2 / G
    for _ in range(60):
        t = math.tanh(k * depth)
        k -= (G * k * t - omega ** 2) / (G * t + G * k * depth * (1 - t * t))
    return k


def wake_period(speed, depth):
    """Cusp waves travel at speed x cos(35.3 deg) in deep water."""
    celerity = min(speed * math.cos(math.radians(35.27)), .98 * math.sqrt(G * depth))
    low, high = 1e-6, 1e3
    for _ in range(80):
        k = math.sqrt(low * high)
        low, high = (k, high) if G / k * math.tanh(k * depth) > celerity ** 2 else (low, k)
    return 2 * math.pi / (low * celerity)


def wind_power(fetch, mean_speed, onshore=.32):
    """Yearly mean wind-wave power at a bank, W/m, for a short fetch (Shore
    Protection Manual, deep water). Speeds follow a Rayleigh distribution.
    `onshore` = share of time blowing onshore x mean cosine (1/2 x 2/pi for
    winds from all directions equally)."""
    speed = np.linspace(.25, 6 * mean_speed, 240)
    density = math.pi / 2 * speed / mean_speed ** 2 * np.exp(-math.pi / 4 * (speed / mean_speed) ** 2)
    stress = .71 * speed ** 1.23
    height = .0016 * np.sqrt(G * fetch / stress ** 2) * stress ** 2 / G
    period = .2857 * (G * fetch / stress ** 2) ** (1 / 3) * stress / G
    power = RHO * G * height ** 2 / 16 * G * period / (4 * math.pi)
    return float(onshore * (power * density).sum() * (speed[1] - speed[0]))


def passage(channel, vessel, soil, waves=6., wave_factor=1.):
    """Wake at the bank from one passage. `waves` is the number of full-height
    waves that carry the same energy as the whole train."""
    p = primary(channel, vessel)
    distance = max(channel.top_width / 2 - abs(vessel.offset) - vessel.beam / 2, .5)
    height, valid = wake_height(vessel.volume, vessel.speed, channel.depth, distance)
    height *= wave_factor
    period = wake_period(vessel.speed, channel.depth)
    k, h = wave_number(period, channel.depth), channel.depth
    celerity = 2 * math.pi / (period * k)
    group = celerity / 2 * (1 + 2 * k * h / math.sinh(min(2 * k * h, 600)))
    flux = RHO * G * height ** 2 / 8 * group
    # Waves act on the bank toe; take stress in water one wave height deep.
    toe = max(height, .1)
    kt = wave_number(period, toe)
    orbital = math.pi * height / (period * math.sinh(kt * toe))
    # Mean of |sin|^2 over a wave is 1/2.
    wave_stress = .5 * RHO * soil.friction * orbital ** 2 / 2
    current_stress = .5 * RHO * soil.friction * p['return_current'] ** 2
    excess = (max(wave_stress - soil.critical_stress, 0) * waves * period
              + max(current_stress - soil.critical_stress, 0) * vessel.length / vessel.speed)
    # Drawdown passes the bank as one long wave lasting length / speed.
    drawdown_energy = RHO * G * p['drawdown'] ** 2 / 8 * math.sqrt(G * channel.mean_depth) * vessel.length / vessel.speed
    return dict(p, distance=distance, drawdown_energy=drawdown_energy, wake_height=height, wake_period=period, wake_in_range=valid,
                energy=flux * waves * period, wave_stress=wave_stress, current_stress=current_stress, excess_impulse=excess)


def annual(channel, vessels, soil, waves=6., wave_factor=1.):
    rows = [(v, passage(channel, v, soil, waves, wave_factor)) for v in vessels]
    power = sum(v.passages * r['energy'] for v, r in rows) / YEAR
    impulse = sum(v.passages * r['excess_impulse'] for v, r in rows)
    drawdown = sum(v.passages * r['drawdown_energy'] for v, r in rows) / YEAR
    return dict(mean_wave_power=power, mean_drawdown_power=drawdown, wave_power_retreat=soil.marsh_erodibility * power,
                excess_shear_retreat=soil.shear_erodibility * impulse, background_retreat=soil.background_retreat), rows


def uncertainty(channel, vessels, soil, spread, samples=1000, seed=1):
    """5, 50 and 95 percent bounds. `spread` gives standard deviations: log scale
    for erodibility, critical stress, wave height and traffic; fraction for speed."""
    rng, power, shear = np.random.default_rng(seed), [], []
    for _ in range(samples):
        factor = lambda key: math.exp(rng.normal(0, spread.get(key, 0)))
        s = replace(soil, marsh_erodibility=soil.marsh_erodibility * factor('marsh_erodibility'),
                    shear_erodibility=soil.shear_erodibility * factor('shear_erodibility'),
                    critical_stress=soil.critical_stress * factor('critical_stress'))
        quick, traffic = max(.3, 1 + rng.normal(0, spread.get('speed', 0))), factor('traffic')
        fleet = [replace(v, speed=v.speed * quick, passages=v.passages * traffic) for v in vessels]
        result = annual(channel, fleet, s, max(1, 6 * factor('waves')), factor('wave_height'))[0]
        power.append(result['wave_power_retreat'])
        shear.append(result['excess_shear_retreat'])
    return {name: np.percentile(x, [5, 50, 95]).tolist() for name, x in (('wave_power_retreat', power), ('excess_shear_retreat', shear))}


def slow_down(channel, vessels, soil, factors=(1, .9, .8, .7, .6)):
    """Yearly wake power as every vessel slows, relative to today."""
    base = annual(channel, vessels, soil)[0]['mean_wave_power']
    return {f: annual(channel, [replace(v, speed=v.speed * f) for v in vessels], soil)[0]['mean_wave_power'] / base for f in factors}


def read_passages(path, years):
    """One Vessel per passage from ais_passages.py, scaled to a year."""
    require(years > 0, 'years must be positive')
    with open(path, newline='') as f:
        return [Vessel(r['name'] or r['mmsi'], float(r['length_m']), float(r['beam_m']), float(r['draft_m']),
                       max(float(r['speed_m_s']), .3), float(r.get('block') or .6), 1 / years) for r in csv.DictReader(f)]


def load(path):
    data = json.loads(Path(path).read_text())
    known = {f.name for f in fields(Vessel)}
    vessels = [Vessel(**{k: v for k, v in item.items() if k in known}) for item in data['vessels']]
    keep = lambda cls, d: cls(**{k: v for k, v in d.items() if k in {f.name for f in fields(cls)}})
    return keep(Channel, data['channel']), vessels, keep(Soil, data['soil']), data.get('spread', {})


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('case')
    parser.add_argument('--passages', help='CSV from ais_passages.py; replaces the vessel list')
    parser.add_argument('--years', type=float, default=1, help='period covered by --passages')
    parser.add_argument('--observed-retreat', type=float, help='surveyed m/yr; reports the erodibility it implies')
    args = parser.parse_args()
    try:
        channel, vessels, soil, spread = load(args.case)
        if args.passages:
            vessels = read_passages(args.passages, args.years)
        total, rows = annual(channel, vessels, soil)
        print(f'{"vessel":<22}{"m/s":>5}{"limit":>7}{"drawdown":>10}{"current":>9}{"wake H":>8}{"T":>6}{"wake share":>12}{"drawdown share":>16}')
        whole_long = max(sum(v.passages * r['drawdown_energy'] for v, r in rows), 1e-300)
        whole = max(sum(v.passages * r['energy'] for v, r in rows), 1e-300)
        for v, r in rows[:40]:
            note = '' if r['wake_in_range'] else '  outside fitted speeds'
            print(f'{v.name[:21]:<22}{v.speed:5.1f}{r["limit_speed"]:7.1f}{r["drawdown"]:9.2f}m{r["return_current"]:9.2f}{r["wake_height"]:7.2f}m'
                  f'{r["wake_period"]:5.1f}s{v.passages * r["energy"] / whole:11.0%}{v.passages * r["drawdown_energy"] / whole_long:16.0%}{" near limit speed" if r["near_limit"] else ""}{note}')
        print(f'\nYearly mean power at the bank: short wakes {total["mean_wave_power"]:.3g} W/m, drawdown {total["mean_drawdown_power"]:.3g} W/m')
        for name, (low, middle, high) in uncertainty(channel, vessels, soil, spread, 300 if len(vessels) < 50 else 50).items():
            print(f'{name.replace("_", " ")}: {total[name]:.3g} m/yr   (5-95%: {low:.2g} to {high:.2g})')
        print(f'background retreat supplied: {soil.background_retreat:.3g} m/yr')
        print('Wake power if all vessels slow to 90/80/70%: ' + ', '.join(f'{x:.0%}' for x in list(slow_down(channel, vessels, soil, (.9, .8, .7)).values())))
        if args.observed_retreat is not None:
            caused = args.observed_retreat - soil.background_retreat
            require(caused > 0, 'Observed retreat must exceed the background rate')
            print(f'Erodibility implied by {args.observed_retreat:g} m/yr: {caused / total["mean_wave_power"]:.3g} m/yr per W/m '
                  f'({caused / total["wave_power_retreat"]:.1f} x the value supplied)')
    except (ValueError, KeyError, TypeError, OSError) as error:
        parser.error(str(error))


if __name__ == '__main__':
    main()
