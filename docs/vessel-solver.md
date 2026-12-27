# Vessel wake solver, with locks, sediment and bed change

Status, 27 December 2026. **Experimental.** Checked against canal theory and simple balances. One
[comparison with tanker model tests](validation/tanker-canal/README.md) gave **mixed results**: sinkage was
2% low at the highest speed but 20% and 43% low at the slower two. Not yet compared with a measured
passage or a real lock.

The vessel is held still while the water, bed and banks move past it. The mesh is fitted to the
hull. This replaces the earlier approach of pushing a hull through a fixed mesh, which was
noisy, too coarse at the waterline and never settled. It runs on standard OpenFOAM v1912
`interFoam` with a small added library, `libvesselSources`.

The easiest way in is the [desktop app](../GUI_README.md#vessels-locks-and-bed).

## Run it from the command line

```bash
source /path/to/openfoam/env.sh            # see scripts/setup-openfoam-ubuntu.sh
wmake libso applications/libraries/vesselSources
wmake applications/solvers/sedimentInterFoam       # only for sediment
pip install -r requirements-vessel.txt
python vessel_case.py run tutorials/vesselWake/barge.json barge
python vessel_case.py report barge
python visualize_vessel.py barge --output barge.mp4
```

| Example | Shows |
| --- | --- |
| `barge.json` | 59 m barge in a 45 m canal, finds its own sinkage and trim |
| `workboat.json` | Twin-propeller boat, banks sloping 1 in 3 |
| `lock-full-cycle.json` | Vessel enters, stops, rises with the chamber and leaves |
| `lock-filling.json` | Chamber fills through opening sector gates |
| `lock-passage.json` | Boat enters, gates close behind it and open ahead |
| `barge-sediment.json` | Barge passage with bed and bank erosion and shoaling |
| `barge-reshaping.json` | Canal section changing over ten years |
| `lock-salt.json` | Salt water passing a lock, one gate at a time |
| `lock-sediment.json` | Muddy water filling a chamber |

## What it models

| Part | How |
| --- | --- |
| Hull | Barge, tow or workboat from length, beam and draft, or your own STL |
| Sinkage and trim | Solves for the position where lift and turning moment balance the weight |
| Propeller | Thrust and swirl; thrust can follow the hull's own drag |
| Channel | Flat bed with vertical or sloping banks; vessel can sail off-centre (`full: true`) |
| Current | `current`: river or tide over the ground, positive when it follows the vessel; not with a lock |
| Ends | Absorb long surges, which otherwise bounce along the canal |
| Air | Stray jets under the hull are capped; water is never touched |
| Results | Fall in water level, return current, drag, and shear on bed and banks |

## Locks and gates

Add a `lock` and a fixed `domain` to a case:

```json
"speed": 0, "domain": [-60, 60], "hull": {"kind": "none"},
"lock": {
  "length": 40, "width": 10, "floor": -4, "top": 1.5,
  "levels": [0, 0, 0.5], "duration": 90, "frames": 2,
  "gates": [
    {"x": -20, "kind": "sector", "thickness": 1.6, "opening": [[0, 0]]},
    {"x":  20, "kind": "sector", "thickness": 1.6, "opening": [[0, 0], [15, 0], [60, 1]]}
  ]
}
```

| Setting | Meaning |
| --- | --- |
| `length`, `width` | Chamber between gates, and clear width, m |
| `floor`, `top` | Chamber floor and sill, and top of walls and gates, relative to still water |
| `centre` | Chamber centre when the clock starts, measured from midships |
| `levels` | Starting water level astern of the lock, in the chamber, and ahead |
| `gates[].x` | Gate position from the chamber centre |
| `gates[].kind` | `sector`, `miter`, `slide` or `lift` |
| `gates[].opening` | Timetable of (seconds, 0 shut to 1 open); motion between entries is smooth |
| `gates[].facing` | Side the leaves bulge or point towards: 1 ahead, −1 astern |
| `frames` | Save interval for a movie (`visualize_lock.py`) |

`postProcessing/lock/*/lock.dat` records each gate's opening, the level on both sides, its flow,
and the chamber level.

**Three ways to use it**

- `speed` 0: the chamber fills or empties, with or without a vessel held in it.
- A steady speed: the vessel passes straight through. All water levels must be equal.
- `speeds`, such as `[[0, 1.2], [30, 1.2], [70, 0], [300, 0], [330, 1]]`: the vessel slows, stops in
  the chamber and leaves again. Levels may differ. The vessel starts astern, where the level is 0.

Add `"rise": true` to let the vessel rise, sink and trim with the water.

**Lock limits**

- Gates must be at least two cells thick, so they are usually drawn thicker than the real ones.
  Flow through an opening narrower than about five cells is too low.
- The rising vessel is worked out from smoothed lift, so it lags by about seven seconds. That suits
  filling and squat, not motion in waves, and mooring line forces are not given.
- The vessel stays on its line. It does not drift or turn.
- The model ends act like an endless canal: waves leave, and drawing water lowers the pool a little.
  A real pool that is short or has side basins will behave differently.
- No culverts: filling is through the gates, as at many Louisiana sector-gate locks.
- `lock.dat` gives −(bed depth) for a gate outside the mesh. Water beside the vessel is left out of
  its chamber average.

## Saltwater intrusion

Add `salt` to a lock case to follow salt water passing through it:

```json
"salt": {"astern": 2, "chamber": 2, "ahead": 22, "lockages": 15}
```

Salinities are in g/kg at the start of the run, and the two pools keep theirs. `lockages` per day only
scales the daily average. Salt water is heavier, so it slides under fresh water when a gate opens, and
layering damps the mixing. It works with different water levels, a vessel passing or rising, and sediment.

`python visualize_salt.py FOLDER` makes a movie of the slice along the lock. Set `frames`, because
totals come from the saved flow.

**Salt limits**

- One run is one lockage. Run until the salt stops passing, or the total is too low.
- The pools are endless and do not freshen or salt up over the day.
- Bubble curtains, flushing culverts and salt sumps are not included.
- Temperature is not included, and salt does not make mud clump.
- Gate gaps and leakage of real gates are not included.

## Sediment, erosion and shoaling

Add `"sediment": {}` for defaults. **The defaults are placeholders for soft mud, not measurements.**

| Setting | Meaning |
| --- | --- |
| `grain`, `settling` | Grain size, m, and settling speed, m/s. For mud, include clumping. `settling` 0 uses the grain size |
| `initial` | Sediment already in the water, kg/m³ |
| `ahead`, `astern` | Concentration entering through each open end, kg/m³ |
| `bed_stress`, `bed_rate` | Stress that starts bed erosion, Pa, and the erosion rate at twice that stress, kg/m²/s |
| `bank_stress`, `bank_rate` | The same for the banks |
| `exponent` | 1 for mud, about 1.5 for sand |
| `bed_layer`, `dry_density` | Erodible thickness, m, and dry density of the deposit, kg/m³ |
| `passages` | Passages per year, for the yearly figures |

Sediment is a continuous concentration carried by the water (`sedimentInterFoam`). The bed gains
what settles and loses what is eroded, until its erodible layer runs out. In a passage the ground
moves through the model, so the solver keeps a ledger fixed to the ground. Without a lock, the flow
settles first and the sediment stage follows.

**Sediment limits**

- One sediment size. Rolling grains (`"rolling": true`, Wong and Parker 2006) are for sand and gravel.
- Without `years`, the shape is held fixed and yearly figures simply multiply one passage.
- Mud thickening the water, and consolidation are not included.
- The chamber floor must sit at the channel bed.

## Reshaping the channel over years

Set `years` in `sediment` to let the section change. The flow is worked out, one passage's exchange is
measured, that change is repeated for the passages in the step, the banks are checked, and the flow is
worked out again on the new shape.

| Setting | Meaning |
| --- | --- |
| `years`, `steps` | Time to cover and the least number of times the flow is worked out again. Steps shorten while the section moves more than 5% of the depth, up to three times as many |
| `bank_strength`, `bank_weight` | Undrained strength, Pa, and wet density of the bank, kg/m³ |
| `bank_top`, `overhang` | Bank height above still water, and the undercut that stands before falling, m |
| `debris` | Share of fallen soil that stays at the toe |

A bank falls when it is undercut too far, or when it is taller than Culmann's critical height. The
water-level drop from each passage counts against it, because the wet soil briefly loses its support.

- **Not included:** tides, wind waves, storms, plant roots, layered soil, slow drainage, other traffic, and
  widening above water by waves. Marsh banks often fail in ways this simple check misses.
- Both banks change alike, and the change is the same all along the canal. It does not work with a lock.
- Erosion stops at `bed_layer` below the starting bed.

**Surveyed shapes.** The app takes points from the centreline to above water. In a case file, use
`vessel_case.survey(points)`, which returns the `bed_shape` and `bank_shape` settings. Fine detail near
the waterline is smoothed.

## Checks so far

**Water fall at the bank**, 59 m barge, 2.7 m draft, in a 45 × 4 m canal. Theory is the
one-dimensional Schijf balance. The fall is measured from the level just ahead of the barge.

| Speed | Mesh | Attitude | Solver | Theory | Return current, solver / theory |
| --- | --- | --- | --- | --- | --- |
| 1.4 m/s | standard | at rest | 4.1 cm | 4.6 cm | 0.29 / 0.29 m/s |
| 1.8 m/s | standard | at rest | 8.7 cm | 8.1 cm | 0.36 / 0.40 m/s |
| 2.2 m/s | standard | at rest | 12.9 cm | 13.3 cm | 0.45 / 0.53 m/s |
| 2.2 m/s | fine | at rest | 13.2 cm | 13.3 cm | 0.51 / 0.53 m/s |
| 2.2 m/s | standard | balanced, sinks 10.5 cm | 13.4 cm | 13.3 cm | 0.51 / 0.53 m/s |
| 2.6 m/s | standard | at rest | 17.3 cm | 21.3 cm | 0.59 / 0.71 m/s |
| 2.6 m/s | standard | balanced, sinks 17.9 cm | 20.1 cm | 21.3 cm | 0.66 / 0.71 m/s |

Standard is 75,000 cells and fine is 168,000. Drag differs by 6% between them.
Holding the barge at its resting draft understates the effect near the canal's speed limit
(3.3 m/s here), so let it sink.

Measured from the undisturbed level instead, the fall at 2.2 m/s is 10.8 cm, because the barge
raises the water ahead of it by about 2.6 cm.

The 35 m workboat at 3.8 m/s in a 75 m wide sloping channel gave 10.2 cm against 16.4 cm from
theory, before its position had fully balanced. That theory assumes a vessel long compared with
the canal's width, so it is expected to overstate the fall there.

**Lock**, 40 × 10 m test chamber with a 0.5 m difference in level:

| Check | Result |
| --- | --- |
| Leak past shut sector gates | below 0.03 m³/s |
| Flow with the gate 60% open | about 48 m³/s, within about 10% along the lock once settled |
| Flow coefficient, gap of 5.3 m | 0.68 |
| Flow coefficient, gap of 2.7 m (under 5 cells) | 0.46, too low |

These lock figures predate a fix that stopped the chamber floor from being raised by one cell, so
flow is now somewhat higher. That fault also hid erosion on the chamber bed.

**Full lockage** (`lock-full-cycle.json`): a 20 m boat enters, stops, rises and leaves in one run. It ended
0.58 m up for a 0.6 m difference in level. A moored barge in a second test ended 0.356 m up for 0.36 m.

**Salt wedge**, 25 g/kg against fresh water, 4 m deep: the front ran at about 0.41 √(g′h), against 0.50 for ideal flow
without friction. Expect exchange to be slightly slow. Salt was conserved to within 0.1 kg in 73 t.

**Reshaping** (`barge-reshaping.json`), placeholder soil, 3,000 barges a year for 10 years: the bed scours under the
sailing line, then slows as the canal deepens. Width went from 45.0 to 45.4 m. A coarser choice of steps gave
45.5 m and a section 1 m² larger, out of 162 m². No bank failed in that run.

**Native checks** (`tests/openfoam/validate_vessel.py`): lift matches displaced water within 1%,
propeller thrust and swirl act the right way, absorbing ends cut a late surge from 7,960 to 580 N,
and each gate type holds water when shut and passes it when open.

## Limits

- Short stern waves need about 12 cells per wavelength. The run prints a note when they are not
  resolved. That is true of slow barges here; drawdown and return current are not affected.
- Turbulence is averaged (k–ω SST). Propeller jets and wakes are smoothed.
- The hull shapes are simple. Use an STL for a specific vessel.
- Sinkage is solved for steady running, not for motion in waves.

## Next

1. Repeat the tanker comparison with a finer mesh and a longer canal ahead.
2. Compare with a measured drawdown record and a measured salt lockage.
3. Run Freshwater Bayou vessels at observed speeds.
