# Angular rock in free-surface flow: riprap patch

**Status: experimental demonstration.** It shows the whole chain working. It does not
predict when real riprap fails. See the [development plan](resolved-rock-dem-plan.md).

![Riprap patch at 0.5 s](validation/riprap-patch/frame.png)

[Movie](validation/riprap-patch/riprap-patch.mp4) ·
[rock movement data](validation/riprap-patch/motion.csv)

## Build

```bash
# Ubuntu 24.04 without OpenFOAM: installs v1912 and its source headers (uses apt).
scripts/setup-openfoam-ubuntu.sh /absolute/empty/openfoam-folder
source /absolute/empty/openfoam-folder/env.sh
# Any activated v1912 with source headers:
scripts/build-rock-backend.sh /absolute/empty/source-folder
# or, with the other solvers: ROCK_SOURCE=/absolute/empty/source-folder ./Allwmake --with-rock
python -m pip install -r requirements-rock.txt pyvista matplotlib
```

This downloads a pinned [openHFDIB-DEM](https://github.com/techMathGroup/openHFDIB-DEM)
commit (GPL-3.0), applies [our patch](../scripts/patches/openhfdib-dem-v1912.patch) and builds:

- `HFDIBDEMFoam`: dry rock contact only;
- `interHFDIBFoam`: water, air, turbulence and moving rocks.

The patch ports the library to v1912 and fixes three problems found here. Valid closed
rocks were rejected because local and global vertex numbers were compared, which made
rotation inaccurate. Every rock also rebuilt a search tree of the whole mesh, which
made start-up take minutes. Light bodies made the flow diverge, so the force blend now
depends on density.

## Generate rock models

```bash
python rock_models.py rock_library/recipes/riprap-patch.json /new/folder
python rock_models.py rock_library/recipes/bedrock-three-joints.json /other/folder
```

A recipe with its seed always gives the same files. Riprap recipes set the gradation
(percent finer by mass), axis ratios and solid volume. Bedrock recipes set joint sets by
dip, direction, spacing and scatter; the generator marks blocks that are free to lift
out as loose and writes the rest as `fixed-bed.stl`. `fluid-shapes` holds blocks shrunk
by half the joint opening. There is no bedrock flow case yet.

## Run the test

```bash
tutorials/riprapPatch/Allrun /absolute/new/folder      # a few hours on two cores
python visualize_riprap.py /absolute/new/folder/flow --output riprap.mp4
```

The stages are: drop the rocks between side walls, remove the walls and let the pile
slump twice, develop the current around held rocks, then release them as inflow rises.

| Item | Value |
| --- | --- |
| Rocks | 78 convex, D50 25 mm, 2650 kg/m³, friction 0.6 |
| Channel | 0.66 × 0.12 m, 0.12 m design depth, slip side walls |
| Mesh | 202,950 cells, 4 mm near the bed: about **6 across a D50 rock** |
| Turbulence | k–ω SST-DDES, no wall model on the rocks |
| Inflow | 0.8 m/s for 0.8 s, then rising to 1.5 m/s in 0.7 s |

## Result, 24 December 2026

Speeds are discharge divided by design depth; backwater made the actual flow deeper.

| Event | Inflow speed |
| --- | ---: |
| First rock displaced by half a D50 | 0.88 m/s |
| Half of the rocks | about 1.07 m/s |
| 74 of 78 rocks | 1.16 m/s |

Rocks rolled off the crest first, then the whole patch slid. The run was stopped at 0.72 s
of its planned 0.9 s, when the leading rock was about 15 mm from the outlet.

The Isbash formula gives 0.77 m/s for exposed and 1.08 m/s for embedded stone of this
size. Landing in that range is **not** validation, for these reasons:

- Inflow rose at 1 m/s², far faster than a flood or a flume test. Accelerating water
  adds force, and rocks had no time to respond at each speed.
- Water was still adjusting: discharge varied along the channel by up to about 40%.
- The mesh has about 6 cells per rock. In a sphere test the force error was 26% at 5 cells,
  11% at 10 and 2% at 16. Sixteen here would need about 19 times the cells.
- Rocks kept a slight jitter after settling, up to 0.2 m/s for the worst few.
  In an earlier run below 0.3 m/s the median rock moved under 1 mm, but one moved 15 mm.
- The bed is smooth and flat with no filter, toe or edge restraint, so sliding is easier
  than on a real installation.
- One random pack was run. A different seed would give different numbers.

The movie was made before the force-blend fix. For rock at 2650 kg/m³ the blend is the same,
except just after a collision, so the run was not repeated.

**Next:** stop the resting jitter, then repeat with stepped, held speeds on two finer meshes.

`tests/openfoam/validate_rock.py` checks a small settle–spin-up–release sequence.
`dem_step`, `contact_level` and `young` in `riprap_case.py` trade contact accuracy for time.
The chosen contact settings were six times faster than finer ones and changed positions
by 0.4 mm on average over a 0.01 s collision test.
