# Resolved rock CFD–DEM: feasibility checks, 24 December 2026

Short experiments behind [the development plan](../../resolved-rock-dem-plan.md).
They test whether an approach is workable. They are **not** validation of any
river, riprap or bedrock prediction. Numbers are in [results.json](results.json).

## 1. The existing library runs on this repository's OpenFOAM

[openHFDIB-DEM](https://github.com/techMathGroup/openHFDIB-DEM) (GPL-3.0) moves
STL-shaped solids through an OpenFOAM mesh and resolves their contacts. Its
`3.0_com` branch targets OpenFOAM v2412 and includes `interHFDIBFoam`, a
free-surface version. [`openhfdib-dem-v1912.patch`](../../../scripts/patches/openhfdib-dem-v1912.patch) ports the library and that
solver to v1912. Three bundled v2412 surface headers are removed; the other edits
replace a handful of newer API calls. A clean patched checkout built and
reproduced the channel run's rock velocities exactly.

Build it with `scripts/build-rock-backend.sh`; see the [riprap guide](../../riprap-patch.md).
The patch has since gained two fixes described there. These checks used the first version.

v1912 lacks the variable-density turbulence option, so the port uses the same
incompressible turbulence interface as `sedimentInterFoam`.

## 2. Free surface + DDES + a loose angular rock

`cases/channel-ddes-rock`: periodic 0.24 × 0.12 × 0.10 m channel, 0.07 m of water
driven at 0.8 m/s, one 24 mm icosahedral rock (6 cells across), `kOmegaSSTDDES`.
It completed 0.15 s in 157 steps with water volume conserved. The start is
impulsive and the rock under-resolved, so its trajectory means nothing physically.
Run `blockMesh`, `setFields`, `interHFDIBFoam`.

## 3. Fluid force accuracy and the added-mass limit

`cases/submerged-sphere`: a 20 mm sphere released in still water at 10 cells per
diameter. Theory is the inviscid, unbounded result with added-mass coefficient 0.5.

| Solid density (kg/m³) | Acceleration (m/s²) | Theory | Outcome |
| ---: | ---: | ---: | --- |
| 2650 | −4.55 | −5.14 | Stable, 11% low |
| 600 | 2.63 | 3.57 | Stable, 26% low |
| 250 | – | – | **Diverged**, alternating sign |
| 120 | – | – | **Diverged**, alternating sign |

Both errors fit an effective added mass near 0.9 of the displaced mass, not 0.5.
Viscosity and the box explain only a small part. One resolution was tested, so
convergence is unknown. The divergence is the added-mass instability of explicit
coupling. Real rock is dense enough to avoid it in open water, but not in a tight joint.

**Update, same day.** Both problems were followed up:

- *Stability.* The library blended half of each new force with the old one. That is stable
  only while the blend is below 2/(1 + added mass/body mass). The patch now sets it from the
  body's density. The 250 and 120 kg/m³ spheres rise smoothly; heavier results are unchanged.
  Thin gaps and flat floating hulls need a larger `addedMassCoeff` in `HFDIBDEMDict`.
- *Accuracy.* For 2650 kg/m³ the error falls with refinement: **26%, 11% and 2%** at 5, 10
  and 16 cells per diameter. Smooth spheres in one short test; angular rocks in turbulent flow
  may need more.

To change the density, edit `rho` in `constant/HFDIBDEMDict`.

## 4. Sphere clumps instead of polyhedra

`clump_feasibility.py` uses the LAMMPS version already pinned here. A rigid clump
under a known force and torque accelerates correctly to rounding error when
its true mass and inertia are supplied. Two adapter changes are required: build with
`PKG_RIGID=ON`, and set `comm_modify cutoff` above the largest rock's extent.

A clump cube was then dragged across a clump bed with friction 0.5. Truly flat
faces would give 0.5 throughout.

| Block | Mean shear/normal | Peak |
| --- | ---: | ---: |
| Aligned lattices, five variants | 0.50–0.61 | **0.80–1.05** |
| Lattice rotated 20° | 0.51 | 0.53 |

Aligned sphere bumps interlock. That is tolerable for tumbling riprap and wrong
for matched joint faces, which are aligned by construction.
Script: `python clump_feasibility.py` (needs `lammps`, `numpy`, an MPI runtime).
