# Vessel hull, wake and bank erosion: solver design

Status, 24 December 2026. **Working now:** the screening model `bank_erosion.py`, the
traffic reader `ais_passages.py`, and a [towed-barge feasibility run](validation/vessel-wake/README.md).
**Update, 26 December:** the 3-D hull solver is built, with the vessel held still and a fitted mesh
rather than the moving hull proposed below. It includes sinkage, trim, a propeller and locks. See the
[vessel solver guide](vessel-solver.md). The bank response model is still design only.

**Goal.** Estimate how much bank retreat vessel traffic causes in narrow canals and
bayous of southern Louisiana, and how far slower speeds, traffic changes or bank
protection would reduce it.

## 1. What the setting demands

**Two kinds of wave matter.** A slow, wide tow in a narrow canal pushes water back past its
hull. The water level at the bank drops, a strong current runs along it, then the level
surges back. Fast crew boats and shrimp boats make short, steep wakes. A solver tuned only
for wakes would miss the tows. A Louisiana project report blames double-wide barges on the
GIWW for added erosion through water-level fluctuation.

**Speed near the channel limit dominates.** A displacement hull cannot exceed the Schijf
limit speed. Close to it, drawdown and waves climb steeply. For a 10.7 m wide barge drawing
2.7 m in a 60 × 4 m channel, the limit is about 3.7 m/s.

**The banks are weak and fail in more than one way.** Organic soil erodes under waves, is
undercut at the toe, then topples in blocks. Fast drawdown also leaves the bank saturated
and unsupported. A sand-transport formula does not describe this.

**Other causes overlap.** Wind waves, tides, storms, subsidence and salt stress also remove
marsh. The vessel share must be separated out, not assumed.

### Retreat reported on Louisiana channels

| Channel | Retreat | Source |
| --- | --- | --- |
| Freshwater Bayou Canal, 1968–1992 | 3.8 m/yr each bank; width grew from 53 m (1967) to 178 m (1990) | [ME-13](https://www.lacoast.gov/reports/project/3890986~1.pdf) |
| Freshwater Bayou Canal, east bank, 1995–96 | 2.0 m/yr | same |
| GIWW near Perry Ridge, north bank | 3.05 m/yr | [CS-24](https://www.lacoast.gov/reports/project/3891283~1.pdf) |
| GIWW near Sweet Lake | 2.0 m/yr | [ME-09](https://lacoast.gov/reports/project/3890854~1.pdf) |

Freshwater Bayou is the best first hindcast: long record, known original section, and a later
rock dike to compare with. **A first hindcast is done:** see [Freshwater Bayou](freshwater-bayou.md).
No wake measurements were found.

## 2. Architecture

Run many cheap estimates and a few expensive ones, and use the expensive ones to correct
the cheap ones.

```text
AIS + camera counts ──> passages by class, speed, draft
                               │
survey, lidar, soil tests ──>  A. screening model ──> annual retreat with uncertainty
                               ▲          │
              correction table │          └─> picks the passages worth simulating
                               │
                   B. vesselInterFoam: hull, drawdown, wake, propeller jet
                               │ water level and velocity at the bank toe
                               ▼
                   C. bank response: shear, waves, undercut, block failure, riprap
```

A 3-D run covers one passage; a year has thousands. So 3-D results become a table of
drawdown, current and wake height against speed, blockage and distance.

### A. Screening model (working)

`bank_erosion.py` computes, per vessel class:

- limit speed, drawdown and return current from 1-D continuity and energy (Schijf);
- short-wake height from Sorensen and Weggel (1984), and its period from wave theory;
- energy per passage for wakes and for drawdown, reported separately;
- yearly retreat two ways: marsh erodibility × mean wave power, and excess shear stress;
- 5–95% bounds, the effect of slowing down, and the erodibility an observed rate implies.

```bash
python bank_erosion.py wake_library/bayou-example.json --observed-retreat 3.8
python ais_passages.py AIS_2024_*.csv --gate=-92.300,29.750,-92.290,29.750 --output passages.csv
python bank_erosion.py CASE.json --passages passages.csv --years 1
```

**What the example already shows.** Its traffic and channel are placeholders, so only the
pattern matters. Drawdown carries about 5 times the energy of short wakes. Using short wakes
alone with an erodibility measured in open bays gives 0.16 m/yr, about 25 times less
than the 3.8 m/yr seen on Freshwater Bayou. Real traffic, drawdown, failure by blocks and
other causes must account for the gap. **Do not use open-bay erodibility in canals without
calibrating it.**

The Corps' [Vessel Wake Prediction Tool](https://apps.dtic.mil/sti/pdfs/AD1092183.pdf) offers
nine wake formulas and a random-traffic option. Use it as an independent check.

### B. `vesselInterFoam`: hull and wake

Built on the same VOF equations as `sedimentInterFoam`.

| Part | Choice | Why |
| --- | --- | --- |
| Hull in a real, irregular channel | Hull moves through a fixed mesh as an immersed boundary (`interHFDIBFoam`) | Runs here, accuracy unproven. Banks, bends and riprap stay in one domain |
| Hull reference runs | Ship-fixed, body-fitted mesh with moving bed and banks | More accurate friction and squat; checks the immersed hull |
| Overset mesh | Fallback, using v1912's `overInterDyMFoam` | Accurate, but fragile at small keel clearance |
| Turbulence | k–ω SST; DDES only for the propeller jet and stern | Drawdown is mostly a pressure effect |
| Propeller | Body force with set thrust, torque and swirl, plus a duct factor | v1912's disk source has no swirl or thrust target, so this is new code |
| Squat and trim | **Solve for balance**, not free motion | See below |
| Far ends | Wave-absorbing zones and a current boundary | Reflections in a canal spoil the record |

**Squat needs care.** The riprap work showed explicit coupling fails when the water a body
must accelerate far outweighs it. A floating hull weighs the same as the water it displaces,
and near the bed it must squeeze out a thin layer. For beam *B*, draft *T* and gap *h* that ratio
is about *B*²/(12 *hT*). A 10.7 m barge with 2.7 m draft and 1.3 m clearance gives 2.7; a
32 m wide tow with 2.3 m clearance gives about 13. The library's original scheme
failed between about 1.5 and 3.6. It is now
[fixed for compact bodies](validation/rock-dem-feasibility/README.md), and stayed stable near 8,
but flat hulls over a thin gap are untested. So sinkage and trim should be adjusted slowly
until lift balances weight, with full dynamic motion left for later.

### C. Bank response

`bankErosion`, run after each passage from the recorded water level, velocity and stress:

1. **Surface erosion:** rate = *k*d(τ − τc), with separate values for root mat, peat and clay.
2. **Wave attack at the edge:** calibrated power law; captures what shear alone misses.
3. **Undercut and toppling:** when the overhang's weight exceeds root and soil strength,
   remove the block and leave debris at the toe.
4. **Drawdown stability:** bank strength against the water level dropping faster than it drains.
5. **Transport:** pass eroded mud to the existing suspended-sediment equation, with a mud class.
6. **Protection:** place riprap or a rock dike with `rock_models.py` and test it in the
   simulated wake with the riprap solver.

Update the bank shape in steps of many passages, not within one.

## 3. Tools that would help most

| Tool | Status | Value |
| --- | --- | --- |
| `ais_passages.py`: passages, speed, class at a gate | **Working** on test data | Turns public AIS into yearly traffic |
| `bank_erosion.py`: screening, slow-speed test, calibration | **Working** | First answers without CFD |
| Bank retreat from aerial photos and lidar | To build | The number everything is calibrated to |
| Section builder from survey, lidar and terrain files | Extend `terrain_geometry.py` | Real banks in the 3-D runs |
| Louisiana soil table by marsh type, with source and range | To build | Replaces today's placeholder shear values |
| Wind-wave power by bank and season | To build | Separates vessel from wind erosion |
| Gauge reader: splits drawdown from short wakes | To build | Validates each passage |
| Hull library: jumbo barge tows, crew, supply and shrimp boats | To build | STL hulls and drafts for both solvers |
| Scenario report: speed limits, tow width, bank protection | To build | Metres of bank saved per option |

**AIS blind spot.** Small boats often carry no transponder and may make the worst wakes. A
camera count of a few weeks at the gate gives a correction factor.

### Field data, most useful first

1. Two pressure gauges at the bank toe and one current meter, sampling at 4 Hz or faster, for
   2–4 weeks with a time-synchronised camera or AIS receiver.
2. Bank lines from repeat photography or lidar over 10 years or more.
3. Cross-sections every few hundred metres, including the underwater toe.
4. Jet erosion and vane-shear tests in each bank layer, root mat included.
5. Erosion pins on paired sheltered and exposed banks.

## 4. Phases and exit tests

| Phase | Build | Exit test |
| --- | --- | --- |
| **1. Site screening** (first pass done, measured data pending) | Real traffic, section and retreat for one canal | Hindcasts Freshwater Bayou widening within a factor of 2 on years not used for calibration |
| **2. Fixed-attitude hull** | `vesselInterFoam`, absorbing ends, hull library | Drawdown and return current within 10% of theory at low blockage, and of confined-canal model tests; three meshes agree |
| **3. Squat and propeller** | Balance solver, thrust and swirl source | Benchmark hull squat and resistance within 10%; jet matches near-bed thruster measurements |
| **4. Field passages** | Louisiana sections and vessels | Drawdown within 20% and wake height within 30% over at least 20 measured passages |
| **5. Bank response** | Layered erosion, block failure, drawdown stability | Retreat pattern and rate at a site not used for calibration |
| **6. Decisions** | Correction table, scenario report, riprap checks | Ranks speed and protection options with stated uncertainty |

Phases 1 and 2 can start together. **Phase 1 decides the rest:** if wind waves or
subsidence explain most retreat at a site, detailed vessel CFD there is not worth its cost.

### Validation sources

| Source | Use | Caution |
| --- | --- | --- |
| [Illinois River tow, Kampsville](https://apps.dtic.mil/sti/pdfs/ADA482922.pdf) | Water level and current as a 3 × 4 barge tow passes | Larger river than a canal; the report gives no error figures |
| [Du et al., 2020](https://www.sciencedirect.com/science/article/abs/pii/S0029801820305874) | OpenFOAM, inland vessels in confined channels against towing tanks | Abstract reviewed only |
| [BAW canal study](https://henry.baw.de/server/api/core/bitstreams/126619be-89f5-4bac-85e2-82f0f4267ba1/content) | Compares four tools for vessel waves in a canal | Search extract only; the document could not be opened |
| [Squat study: DTC, KCS and KVLCC2](https://core.ac.uk/download/326238451.pdf) | Squat and resistance in shallow water | Seagoing hulls, search extract only |
| [Confined thruster jet measurements, 2026](https://doi.org/10.1061/JHEND8.HYENG-14383) | Near-bed velocity under inland-vessel thrusters | Search extract only |

## 5. Assumptions and limits of the screening model

- One steady speed in a straight prismatic channel. Bends, passing vessels and berths are outside it.
- Schijf theory averages across the channel; near the hull or an off-centre track it is low.
- The wake formula was fitted to seven ships at depth-based Froude numbers of 0.2–0.8.
  It has not been checked for barge tows or planing boats. Its coefficients were read from a poor
  scan together with their commonly cited form: **check them against the original paper**.
- Six full-height waves stand in for each wake train. This is an assumption, varied in the bounds.
- Marsh erodibility of 0.42–0.54 m/yr per W/m comes from
  [salt-marsh edges exposed to wind waves](https://www.nature.com/articles/s41598-026-39843-3).
  The example's shear erodibility and critical stress are placeholders without a source.
- Stress at the toe uses one constant friction factor.
- Retreat from drawdown is not computed, only its energy. No measured rate was found.
- AIS speed is over ground; adjust for current.
