# Shoaling and scour from lock gates, with SPH

Status, 30 December 2026. **Experimental**, and not compared with a real lock.

This model answers one question: what does working the gates do to the bed? There is no vessel, no salt and no bank erosion. For those, use the
[vessel and lock solver](vessel-solver.md).

SPH (smoothed particle hydrodynamics) follows moving particles of water instead of a fixed grid. That suits gates that move, jets and splashing. The solver is one C file,
`applications/sph/lockSph.c`, written for this project. DualSPHysics was considered, but it has no suspended mud, so mud, sand and bed exchange would have had to be added to it.

```bash
python lock_sph.py run tutorials/lockSph/sector-1m.json out --size 0.3333    # needs gcc; about 40 minutes on 2 cores, 6 with --size 0.5
python lock_sph.py draw out out.png
python lock_sph.py movie out out.mp4
```

![Bed change from one lockage](images/lock-sph.png)

## One lockage

The upper gate opens and the chamber fills. The gate stands open, shuts, and the lower gate opens to empty the chamber. At each level there is a wait of 10 minutes.
During a wait the water is taken as still, and mud simply sinks. That skips hours of computing.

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
| Sector, 0.5 m | 0.5 m | 0.24 mm | 0.2 mm | 7 m² | 3 kg |
| Sector, 0.5 m, opened in 15 s | 0.5 m | 0.23 mm | 0.1 mm | 8 m² | 5 kg |
| Lift, 0.5 m | 0.5 m | 0.24 mm | 0.2 mm | 35 m² | 10 kg |
| Sector, 1 m | 0.5 m | 0.22 mm | 0.9 mm | 56 m² | 25 kg |
| Sector, 1 m | 0.33 m | 0.23 mm | 1.2 mm | 72 m² | 35 kg |

- **Shoaling comes from the waits, not the gates.** Mud settles while the chamber stands still. The type and speed of gate hardly change it.
- **Scour is a narrow tongue.** Each jet clears a strip about 3 m wide and 10 to 14 m long down the middle, and mud piles up just beyond it.
- **Level difference matters most.** Going from 0.5 m to 1 m lifts about nine times as much mud.
- **Lift gates scour more widely** than sector gates at the same difference, because the water leaves along the floor.

**Many lockages.** `sector-chain.json` runs five lockages with a changing bed, each standing for a longer stretch, 631 in all. That is six weeks at 15 a day:

- The chamber gains 14 cm on average, and up to 29 cm in ridges beside the jet, 13 m inside the upper gate.
- The jets sweep their strip down to the hard floor within about 100 lockages and keep most of it clear.
- Past the apron, the lower gate's jet takes the soft mud and about 2 to 3 cm of the firm ground.

![Bed change after 631 lockages](images/lock-sph-chain.png)

## Checks

| Check | Result |
| --- | --- |
| Dam break, 4.5 m onto 4 m, against Stoker's exact solution | level within 0.04 m, speed 8% high |
| Mud settling in still water | 8% below the hand calculation |
| Mud lost or gained in a lockage | under 0.1% of what moved |
| Flow through a sector gate a sixth to a fifth open | coefficient 0.64 to 0.71 (OpenFOAM model: 0.68) |
| Particles of 0.5 m against 0.33 m | shoaling within 3%, deepest scour 25% and mud lifted 40% higher with the finer |

`tests/test_lock_sph.py` repeats the first four on coarse particles.

## Settings

| Setting | Meaning | Default |
| --- | --- | --- |
| `lock` | `length`, `width`, `floor`, `top`, `canal` width, `levels` [astern, chamber, ahead] | 40, 10, −4, 1.5, 20, [0, 0, 0.5] |
| `cycle` | seconds to `open`, `stand`, `close`, and `wait` | 45, 5, 20, 600 |
| `gate` | `sector` or `lift` | `sector` |
| `sediment.mud`, `sand` | kg/m³ in the canal [astern, ahead] | [0.2, 0.2], [0, 0] |
| `sediment.mud_settling` | m/s | 0.0005 |
| `sediment.fresh_moves`, `native_moves` | shear that starts to lift soft mud and firm ground, Pa | 0.15, 0.6 |
| `sediment.apron`, `soft` | hard floor past the lock, and soft mud at the start, m | 5, 0.05 |
| `stages` | lockages each run stands for | [1] |

## Limits

- **All sediment values are typical, not measured.** Settling speed, mud in the water and bed strength set the size of every number here.
- One lock size has been tried, and it is a test lock, not a real one.
- Openings under about four particles are poorly resolved. Valves in the gates were tried and left out for this reason.
- Gates are 1.3 to 2 m thick, more than real ones, and slide sideways instead of swinging. A closing gate pushes out more water than it should, which raises the end level by up to 0.1 m.
- The two leaves mirror each other, so the jet cannot swing to one side.
- During waits, leftover currents, density currents from muddy water and passing vessels are left out. These would stir up mud, so shoaling may be too high.
- Settled mud does not harden with time. Sand inside firm mud comes out only as the mud does.
- In a chain, each run stands for many lockages, stretched in a straight line until the next run.
