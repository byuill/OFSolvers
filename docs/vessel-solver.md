# Vessel wake solver, with locks, sediment and bed change

Status, 26 December 2026. **Experimental.** Checked against canal theory and simple balances.
**Not yet compared with a measured passage, model test or real lock.**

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
| `lock-filling.json` | Chamber fills through opening sector gates |
| `lock-passage.json` | Boat enters, gates close behind it and open ahead |
| `barge-sediment.json` | Barge passage with bed and bank erosion and shoaling |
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

**Two ways to use it.** With `speed` 0, pools at each end hold their levels and the chamber
fills or empties, with or without a vessel held in it. With a speed, the lock travels past the
vessel, and all water levels must be equal.

**Lock limits**

- Gates must be at least two cells thick, so they are usually drawn thicker than the real ones.
  Flow through an opening narrower than about five cells is too low.
- The vessel keeps one speed and does not rise with the filling chamber or drift. It cannot
  stop in the lock. Vessel levels and mooring forces in a filling chamber are therefore not yet reliable.
- The pool ends hold a fixed level and reflect waves, so fast gate openings slosh more than in a long
  canal. Use realistic opening times and a longer `domain` when the peak level matters.
- No culverts: filling is through the gates, as at many Louisiana sector-gate locks.
- `lock.dat` gives −(bed depth) for a gate outside the mesh, and its chamber average is
  skewed while a vessel is inside.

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

- The bed shape is held fixed during a run. Changes per passage are hundredths of a millimetre here,
  so that is fair for one passage, but not for years of change.
- Yearly figures multiply one passage. They ignore changing shape, tides and other traffic.
- One sediment size, carried in suspension. Sand rolling along the bed is not included.
- Banks lose surface material only. They do not undercut or collapse, which matters in marsh.
- Salt, mud thickening the water, and consolidation are not included.
- The chamber floor must sit at the channel bed.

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

1. Compare with a measured passage or published confined-canal test.
2. Let the vessel slow, stop and rise in the chamber.
3. Run Freshwater Bayou vessels at observed speeds.
