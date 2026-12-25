# Plan: free-surface river flow with resolved rock DEM

Status, 24 December 2026: the build tooling (Phase 0) and rock generators (Phase 1) exist,
and a [riprap demonstration](riprap-patch.md) runs. Phase 2 is under way:
force error on a released sphere falls to 2% at 16 cells across, and light bodies are now stable.
Its friction, restart and scaling tests remain, and Phases 3 onward are not started.
Earlier scratch tests are in [rock-dem-feasibility](validation/rock-dem-feasibility/README.md).

**Goal.** Simulate open-channel flow with a real water surface, RANS or
eddy-resolving turbulence, and rocks of true angular shape that can slide, rotate,
lift and collide. Target problems are riprap failure and plucking of
fractured bedrock.

## 1. Recommendation

Build one new solver, **`rockInterFoam`**, by combining what this repository has with
the openHFDIB-DEM library, and stay on OpenFOAM v1912 for now.

| Decision | Choice | Main reason |
| --- | --- | --- |
| Rock–fluid coupling | Resolved immersed boundary: rocks span at least 10 cells, preferably 16 | Blocks are large relative to the cells needed for the flow. Uplift and torque come from the computed pressure, not a drag formula |
| Rock shape and contact | Polyhedra from STL, via openHFDIB-DEM | Flat joint faces stay flat. Sphere clumps gave up to twice the intended friction on aligned faces |
| Free surface | VOF, as in `sedimentInterFoam` | Already used and tested here |
| Turbulence | k-ω SST for spin-up and screening; SST-DDES/IDDES for rock loads; WALE LES at flume scale | All are in v1912. Rock motion is triggered by pressure peaks that RANS averages out |
| OpenFOAM version | v1912 now; reassess v2412 or later after Phase 3 | The library ported with a small patch, so moving every existing solver first is unnecessary |
| LAMMPS solver | Keep `bedloadDemPimpleFoam` for gravel; extend it later | Thousands of small grains cannot be resolved affordably |

The main alternative was extending the LAMMPS solver to clumps and VOF. It scales
to more particles, but it relies on drag closures and bumpy contact faces, which are
weakest exactly where riprap and bedrock need accuracy.

### What exists and what is missing

| Need | In this repository | In openHFDIB-DEM `3.0_com` | Work left |
| --- | --- | --- | --- |
| VOF free surface | `sedimentInterFoam`, `castle_flume.py` | `interHFDIBFoam` | Merge |
| Moving angular solids | No: `bedloadDemPimpleFoam` is spheres, rigid lid, box channel | Yes | Port done in scratch |
| Rock contact | Spheres | Polyhedra, volume-overlap contact | Verify friction and stacking |
| Turbulence at rock surfaces | – | **None**; all shipped cases are laminar | **Write** |
| Added-mass-stable coupling | – | Unstable for light bodies; **fixed in our patch** | Test tight joints |
| Water pressure in thin joints | – | – | **Write** |
| Rock and bedrock geometry | Simple obstacles, terrain import | Example STLs | **Write** |
| Restart, budgets, QA | Strong conventions | Partial | Extend |

## 2. Method

### Flow

Use the `interFoam` equations with a body force that imposes rock velocity inside
each rock. Lay out cells as cubes near the bed; stretched cells degrade both the
rock surface and the LES filter.

### Turbulence

1. **RANS (`kOmegaSST`)** for initial flow and wide parameter sweeps. Add v1912's
   `multiphaseStabilizedTurbulence` option to limit spurious turbulence at the
   water surface.
2. **`kOmegaSSTDDES` or `kOmegaSSTIDDES`** as the default for rock motion. Attached
   flow on walls and banks is modeled; wakes and separated flow are resolved.
3. **`WALE` LES** for flume validation where the mesh supports it.

For the rock surface, impose *k*, *ω* and a wall-function shear in cells cut by a
rock. The openHFDIB-RANS work does this for static bodies in steady RANS. Extending it
to moving rocks and DDES is new work. Supply DDES and LES runs with resolved inflow
turbulence, by recycling or a synthetic inlet; otherwise the approach flow is too calm.

### Rock motion and coupling

Explicit coupling fails when the water a rock must accelerate outweighs the rock by
some factor. In the sphere tests it was stable at 600 kg/m³ and diverged at 250.
Open-water rock at 2650 kg/m³ is safe, but a tight joint is not. For a square block of
side *L* lifting off a gap *h*, inviscid squeeze flow gives roughly

> added mass / rock mass ≈ L / (67 h)  (density ratio 2.65)

This reaches 3, about where the default relaxed scheme should fail, at *h* ≈ *L*/200:
0.5 mm for a 100 mm block, or 5 mm for a 1 m block. That is an ordinary joint
opening. The solver therefore needs:

- sub-iterations of flow and rock motion within a time step, with Aitken relaxation;
- an added-mass term on the rock side for near-contact blocks;
- a stop with a clear error if sub-iterations do not converge.

### Water pressure in joints

Joints are far thinner than a cell, so meshing them is not practical. Two options, in order:

1. **Shrunken fluid shape.** Contact uses the true block, the flow sees it shrunk by
   half the aperture. Published plucking work used this with a 2 mm aperture.
   It needs at least two or three cells per joint, so it suits flumes only.
2. **Joint network.** Treat each joint as a 2-D sheet with cubic-law flow, driven by
   surface pressure at its mouth, and apply the resulting uplift to the block. Add
   storage and inertia so that pressure pulses propagate. This is what makes field scale feasible.

## 3. Generating the rock models

A single module, `rock_models.py`, with a command line and later a GUI page. Every
model is defined by a small JSON **recipe** including its random seed, so geometry can
be regenerated exactly instead of storing large files.

### Riprap

1. Generate angular rocks as convex hulls of random points, then scale to target
   long/intermediate/short axis ratios. Also accept scanned STLs.
2. Sample sizes from a gradation curve (D15, D50, D85, D100).
3. Compute volume, centre of mass and inertia; reject open or sliver meshes.
4. Drop rocks in a dry DEM run until they settle, then trim to layer thickness.
5. Report achieved gradation, porosity, thickness and largest overlap.

### Fractured bedrock

1. Start from a box or a terrain surface from `terrain_geometry.py`.
2. Define joint sets: dip, dip direction, spacing, scatter, aperture, friction.
3. Cut the volume by successive planes. Every block is then a convex polyhedron,
   the shape type the library handles fastest.
4. Mark blocks fixed or loose. A block is loose only if its geometry lets it move
   into the flow. Merge fixed blocks into one bed surface for `snappyHexMesh`.
5. Check that block volumes sum to the original volume and no blocks overlap.

Planes that end inside the rock (limited persistence) are a later addition.

### What gets saved, and where

```text
rock_models.py                            generator and command line
rock_library/recipes/*.json               versioned recipes with seeds
rock_library/shapes/*.stl                 small reference rocks, under 1 MB each
applications/solvers/rockInterFoam/       new solver
applications/libraries/rockCoupling/      wall treatment, added mass, joints
scripts/build-rock-backend.sh             fetch pinned openHFDIB-DEM and apply patch
tutorials/{riprapFlume,bedrockBlock}/     runnable cases
tests/test_rock_models.py                 geometry tests, run on every push
tests/openfoam/validate_rock.py           native solver checks
docs/validation/rock-*/                   measured results and settings
```

- Generated cases contain `rock-model.json`: recipe, seed, git commit, file hashes
  and mass properties. This follows the existing `river-design.json` pattern.
- Meshes, time folders and large packs stay out of git. Publish benchmark packs as
  GitHub Release files with a checksum in the recipe.
- One branch and pull request per phase, with a version tag when its exit test passes.

## 4. Phases and exit tests

Each phase ends with a pass/fail test. Do not start the next until it passes.

| Phase | Build | Exit test |
| --- | --- | --- |
| **0. Foundation** | Backend script, patch, `rockInterFoam` skeleton, `./Allwmake --with-rock`, native CI | Clean build in CI; existing suites still pass |
| **1. Rock models** | `rock_models.py`, both generators, recipes, tests | Same recipe gives identical files; block volumes sum to within 0.1%; gradation within 5% |
| **2. Trustworthy motion** | Stable coupling, budgets, restart, MPI | Sphere release within 5% of theory on the finest of three meshes; stable at 250 kg/m³; block on an incline slips within 1° of its friction angle; restart matches |
| **3. Turbulence** | RANS and DDES treatment at rock surfaces, inflow turbulence | Mean velocity and stress over a fixed rough bed match flume data; drag on a fixed cube within 10% of a body-fitted mesh |
| **4. Riprap** | Riprap flume case | FHWA test: stable at 0.27 m/s, failed at 0.42 m/s upstream velocity, starting at the upstream abutment corner |
| **5. Bedrock** | Joint pressure model, bedrock case | Tetrahedral-block flume tests: correct removal mode, and critical velocity within the measured scatter |
| **6. Field use** | GUI page, local refinement, semi-resolved LAMMPS tier for gravel | One documented field-scale case with mesh and time-step sensitivity |

Phases 2 and 3 carry the research risk. Phase 1 is independent of them and
useful at once, because its STLs already work with the existing meshing tools.

**Go/no-go after Phase 2.** If the sphere error does not fall with refinement, or
blocks near contact remain unstable, stop and reconsider. The fallbacks are
overset meshes (`overInterDyMFoam`) for a few blocks, or a lattice-Boltzmann
solver such as published plucking studies use.

### Validation data

| Case | Provides | Caution |
| --- | --- | --- |
| [FHWA-HRT-17-054](https://www.fhwa.dot.gov/publications/research/infrastructure/structures/bridge/17054/003.cfm) | Riprap apron at abutments: D50 17 mm, depth 0.17 m, velocity steps from stable to failure | Rock density and shapes not given on the page reviewed |
| [Water SA 51(3), 2025](https://www.scielo.org.za/pdf/wsa/v51n3/07.pdf) | 32 tests of angular riprap on 0.33–0.5 slopes, D50 38 and 75 mm, density 2700 kg/m³ | Per-test data only in figures; ask the authors |
| [Gardner, plucking](https://par.nsf.gov/servlets/purl/10464971) | Tetrahedral block, 2 mm joints, 22% slope, three removal modes, solver comparison | Its own timing of erratic motion did not match the experiment |
| [Teng et al., 2023](https://doaj.org/article/646cb2958f194cbf89356ba756aec9f6) | Single protruding block, critical velocity versus joint orientation | Only the abstract was reviewed |
| [Cho et al., 2022](https://doi.org/10.3389/fenvs.2022.981680) | OpenFOAM rough-bed open channel against experiments | Rigid lid |

## 5. Computing cost

Scaled from the scratch channel run (13.7 µs per cell per step, one core, one rock).
**Treat as order of magnitude.** Contact between many rocks, sub-iterations and parallel
losses are excluded and will add to it. Assumes near-bed refinement and a time step at
half the Courant limit of 0.4.

| Case | Cells per rock | Cells | Core-hours |
| --- | ---: | ---: | ---: |
| One 50 mm rock, 1 m flume, 20 s | 12 | 0.6 M | ~100 |
| 100 mm bedrock block, 2 m flume, 20 s | 24 | 1.2 M | ~300 |
| FHWA-size riprap patch, 1 × 0.5 m, 60 s | 10 | 6.7 M | ~7,000 |
| 10 × 5 m bed, 0.3 m rock, 60 s | 12 | 2.9 M | ~500 |
| 50 × 15 m reach, 0.5 m rock, 120 s | 10 | 6.3 M | ~1,400 |

Small rocks cost more than large ones. Riprap at flume scale is the expensive case,
so validate on a patch, not the whole flume. For comparison, a published
lattice-Boltzmann block simulation used 48 million cells for about 9 hours on 144 cores.

The larger practical limit may be rock count. The library shares every body's contact
data across all ranks, and its largest shipped example has 5,000 bodies. Measure scaling
in Phase 2. Freeze rocks that cannot move and resolve only a window of loose ones.

## 6. Risks

| Risk | Sign | Response |
| --- | --- | --- |
| Rock forces inaccurate at affordable resolution | 11% error at 10 cells across a sphere | Mesh study in Phase 2; correct for the diffuse surface |
| Unstable tight blocks | Alternating velocities | Sub-iterations and added mass |
| Wall treatment fails on moving, rotated faces | Load jumps as a rock crosses cells | Smooth the forcing; accept a pressure-only load for bluff rocks |
| Library changes or is abandoned | – | Pin a commit; keep the patch here; send fixes upstream |
| v1912 is seven years old | Compiler or package breakage | Keep new code behind a small compatibility header |
| Results mistaken for design values | – | Keep the "experimental" label until Phases 4 and 5 pass |

**Licence.** The library is GPL-3.0-or-later, but `interHFDIBFoam`'s own header says
version 3. Keep its notices and distribute the combined solver under GPL-3.0.

## 7. First pull request

Phase 0 and Phase 1 can proceed together:

1. `scripts/build-rock-backend.sh`, modeled on `build-dem-backend.sh`, using the
   [tested patch](../scripts/patches/openhfdib-dem-v1912.patch).
2. Native CI on `ubuntu-24.04`, whose package archive carries v1912 and its source.
3. `rock_models.py` with one riprap and one bedrock recipe, plus tests.
4. Tutorial cases for both, running on a laptop at coarse resolution.

## References

- openHFDIB-DEM: [code](https://github.com/techMathGroup/openHFDIB-DEM), [SoftwareX 2024](https://doi.org/10.1016/j.softx.2024.101871)
- [RANS and wall functions for the same immersed-boundary method](https://arxiv.org/html/2606.06135v1), 2026
- [Semi-resolved VOF–DEM for non-spherical bedload](https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2026WR043410), 2026 (abstract only reviewed); basis for the Phase 6 gravel tier
- [Hybrid resolved–unresolved CFD–DEM with irregular shapes](https://jzhao.people.ust.hk/home/PDFs/2026-JCP-Zhengshou.pdf), 2026 (abstract only reviewed)
- [`multiphaseStabilizedTurbulence` in v1912](https://data.dtu.dk/articles/online_resource/Tutorial_for_multiphaseStabilizedTurbulence_in_OpenFOAM_-_v1912/12154713)
- [LAMMPS granular surfaces](https://doc.lammps.org/Howto_granular_surfaces.html), added July 2026; a route to non-box channels for the LAMMPS solver
