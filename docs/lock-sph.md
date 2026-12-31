# Shoaling and scour from lock gates, with SPH

Status, 31 December 2026. **Experimental**, and not compared with a real lock.

This model answers one question: what does working the gates do to the bed? There is no vessel, no salt and no bank erosion. For those, use the
[vessel and lock solver](vessel-solver.md).

SPH (smoothed particle hydrodynamics) follows moving particles of water instead of a fixed grid. That suits gates that move, jets and splashing. The solver is one C file,
`applications/sph/lockSph.c`, written for this project. DualSPHysics was considered, but it has no suspended mud, so mud, sand and bed exchange would have had to be added to it.

```bash
python lock_sph.py quick tutorials/lockSph/sector-1m.json                    # seconds: shoaling from the waits alone
python lock_sph.py run tutorials/lockSph/sector-1m.json out --size 0.3333    # needs gcc; about 10 minutes on 2 cores, 2 with --size 0.5, 35 with 0.25
python lock_sph.py draw out out.png
python lock_sph.py movie out out.mp4
python lock_sph.py run tutorials/lockSph/sector-chain.json chain --resume    # carry on a chain that was stopped
```

The desktop app has the same model on its **Lock gates: shoaling and scour** page.

![Bed change from one lockage](images/lock-sph.png)

## One lockage

The upper gate opens and the chamber fills. The gate stands open, shuts, and the lower gate opens to empty the chamber. At each level there is a wait of 10 minutes.
The particles sit out the waits, which skips hours of computing. A small layered model takes over (see [the waits](#the-waits)).
The mud in the chamber's water at the start is worked out for a lock in routine use, so that each lockage starts as the last one did.

| Case file | What changes |
| --- | --- |
| `sector-gates.json` | 0.5 m difference, sector gates opened in 45 s |
| `sector-fast.json` | Opened in 15 s |
| `lift-gates.json` | Gates that rise, so water leaves along the floor |
| `sector-1m.json` | 1 m difference in level |
| `sector-chain.json` | 1 m difference, 631 lockages with a changing bed |

## Results

40 × 10 m chamber, 4 m deep, 5 cm of soft mud on the floor, 0.2 kg/m³ of mud in the canal. Per lockage, whole lock:

| Case | Particles | Left in chamber | Most scour | Scoured area | Mud lifted |
| --- | ---: | ---: | ---: | ---: | ---: |
| Sector, 0.5 m | 0.5 m | 0.24 mm | 0.1 mm | 6 m² | 2 kg |
| Sector, 0.5 m, opened in 15 s | 0.5 m | 0.23 mm | none left | none left | 2 kg |
| Lift, 0.5 m | 0.5 m | 0.23 mm | 0.1 mm | 10 m² | 6 kg |
| Sector, 1 m | 0.5 m | 0.21 mm | 0.9 mm | 90 m² | 18 kg |
| Sector, 1 m | 0.33 m | 0.22 mm | 1.0 mm | 89 m² | 21 kg |

"None left" means that the mud settling in the waits covers what the jet took.

- **Shoaling comes from the waits, not the gates.** Mud settles while the chamber stands still. The type and speed of gate hardly change it.
- **Scour is a narrow tongue.** Each jet clears a strip 2 to 3 m wide down the middle. It reaches about 16 m into the chamber and 20 m or more down the lower canal.
- **Level difference matters most.** Going from 0.5 m to 1 m lifts about eight times as much mud.
- **Lift gates lift more mud** than sector gates at the same difference, because the water leaves along the floor.

**Many lockages.** `sector-chain.json` runs five lockages with a changing bed, each standing for a longer stretch, 631 in all. That is six weeks at 15 a day:

- The chamber gains 14 cm on average, and up to 31 cm in ridges beside the jet, 18 m inside the upper gate.
- The jets sweep their strip down to the hard floor within about 100 lockages and keep most of it clear.
- Past the apron, the lower gate's jet takes the soft mud and then digs into the firm ground, 12 cm down on average and 20 cm at most.

![Bed change after 631 lockages](images/lock-sph-chain.png)

## Checks

| Check | Result |
| --- | --- |
| Filling by 1 m, against the OpenFOAM lock model | peak flow 26 to 27 m³/s against 29, chamber level within 0.09 m |
| Fastest water near the bed after 18 s | 2.9 m/s against 3.1 (0.5 m particles: 2.6) |
| How far the jet has come after 24 s | 16 m, against 21 in OpenFOAM (0.5 m particles: 15 m) |
| Dam break, 4.5 m onto 4 m, against interFoam on fine cells | level within 0.08 m, speed within 12% |
| Mud settling in still water | within 1% of the hand calculation |
| Mud lost or gained in a lockage | under 0.1% of what moved |
| Particles of 0.5 m against 0.33 m | shoaling 3% higher with the finer, scoured area the same, deepest scour and mud lifted about 20% higher |

![SPH and OpenFOAM filling the same lock](images/lock-sph-openfoam.png)

OpenFOAM is a second model here, not a measurement. Both used gates that slide straight and open at the same rate. To repeat it:

```bash
python vessel_case.py run tutorials/vesselWake/lock-sph-check.json of
python lock_sph.py compare out of compare.png
```

`tests/test_lock_sph.py` repeats the dam break, the settling and a filling on coarse particles.

## The waits

A gate stands open during each wait. Canal water with more mud in it is slightly heavier than the water in the chamber, so it creeps in along the bed while
clearer water leaves above. The wait model follows this, averaged over the width, along with settling, mixing, and leftover swirl dying away.

`quick` gives the shoaling for the 1 m test lock, in mm per lockage, without the jets:

| Wait at each level | Settling only | With muddy water creeping in |
| ---: | ---: | ---: |
| 2 minutes | 0.05 | 0.05 |
| 5 minutes | 0.10 | 0.11 |
| 10 minutes | 0.16 | 0.20 |
| 20 minutes | 0.23 | 0.41 |
| 30 minutes | 0.27 | 0.63 |
| 60 minutes | 0.33 | 1.24 |

**Shutting the gates soon after a boat has passed is the strongest lever in this model.**

The speed of the creep is tuned with one factor to the
[lock exchange formula](https://libzsf.readthedocs.io/en/latest/theory/processes_and_definitions.html) used for salt in sea locks. That formula was made for salt,
where the difference in weight is far larger than for a little mud. Wind, boats and small currents may swamp such a weak flow in a real lock.

## How the water is pushed

Plain SPH lost the jet within about 10 m, and eddies froze within 25 s of the filling. The big still-water pressure made the particles jostle and lock together. These changes cure most of it:

- Below the surface, the still-water part of the pressure is left out, along with the gravity it balances. It follows the local water level. Half a metre's worth is kept.
- Particles are nudged towards even spacing by moving them, without changing their speed.
- Density follows how closely the particles are really packed, so water cannot go slack.
- Gates are sheets with no thickness, so opening and shutting them does not push water about.

## Settings

| Setting | Meaning | Default |
| --- | --- | --- |
| `lock` | `length`, `width`, `floor`, `top`, `canal` width, `levels` [astern, chamber, ahead] | 40, 10, −4, 1.5, 20, [0, 0, 0.5] |
| `cycle` | seconds to `open`, `stand`, `close`, and `wait` | 45, 5, 20, 600 |
| `gate` | `sector` or `lift` | `sector` |
| `sediment.mud`, `sand` | kg/m³ in the canal [astern, ahead] | [0.2, 0.2], [0, 0] |
| `sediment.mud_settling` | m/s | 0.0005 |
| `sediment.chamber` | mud in the chamber's water at the start, kg/m³ | worked out for routine use |
| `sediment.fresh_moves`, `native_moves` | shear that starts to lift soft mud and firm ground, Pa | 0.15, 0.6 |
| `sediment.apron`, `soft` | hard floor past the lock, and soft mud at the start, m | 5, 0.05 |
| `stages` | lockages each run stands for | [1] |

## Limits

- **All sediment values are typical, not measured.** Settling speed, mud in the water and bed strength set the size of every number here.
- One lock size has been tried, and it is a test lock, not a real one.
- Openings under about four particles are poorly resolved. Valves in the gates were tried and left out for this reason.
- Gates slide sideways instead of swinging, and have no thickness.
- Jets still come out a little short (see the checks), most of all with coarse particles, because the first narrow opening is only a few particles wide.
- With a 1 m difference the lower jet runs to the end of the modelled canal. Raise `approach` in `lock` to see all of it, as `sector-chain.json` does.
- Levels can stand up to 0.08 m off after a lockage.
- The two leaves mirror each other, so the jet cannot swing to one side.
- Passing vessels and wind are left out of the waits. They would stir up mud.
- Settled mud does not harden with time. Sand inside firm mud comes out only as the mud does.
- In a chain, each run stands for many lockages, stretched in a straight line until the next run. The last 5 m of canal are not reliable, because the moving end wall sweeps up mud there.
