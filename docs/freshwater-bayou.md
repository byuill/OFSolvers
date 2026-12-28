# Freshwater Bayou Canal: first application

**Status, 27 December 2026: screening hindcast from public records, plus a first 3D check of the bank.** No site
measurements have been used yet. Use it to compare options
and plan fieldwork, not to set policy or design protection.

```bash
python canal_hindcast.py wake_library/freshwater-bayou.json --output results/
```

## Findings

![Hindcast](validation/freshwater-bayou/hindcast.png)

One unknown, bank erodibility, was fitted to the canal's widening from 53 m (1967) to 178 m
(1990). Later survey rates were then predicted without refitting.

| Possible cause | East bank 1995–2001 | West bank 1998–2024 | Within a factor of 2? |
| --- | ---: | ---: | --- |
| **Surveyed** | **3.03** (2.04–3.40) | **2.3** (1.5–3.0) | |
| Vessel wakes | 2.30 | 2.00 | Yes |
| Vessel drawdown | 1.72 | 1.40 | Yes, but low |
| Wakes and drawdown | 1.74 | 1.42 | Yes, but low |
| Wakes and wind waves | 5.45 | 7.55 | No |
| Wind waves | 11.8 | 24.8 | No |

Rates are metres per year for one bank.

1. **Vessels explain the pattern; local wind waves do not.** Wind waves grow as the canal widens,
   so erosion would have accelerated. It did not.
2. **Wakes fit better than drawdown, but both survive.** All vessel cases run low.
3. **Erodibility here is far above open-bay values.** The wake fit needs 31 m/yr per W/m; salt-marsh
   edges measured in open bays gave about 0.5. The model is probably missing wave energy, bank
   collapse, or both. Treat this number as a site calibration, not a soil property.
4. **Vessel speed is the strongest lever.**

### Unprotected bank, 2026–2045

Retreat in metres, for the 5,916 m of west bank in the 2025–26 rock dike proposal.

| Future | If wakes | If drawdown |
| --- | ---: | ---: |
| Today's traffic, old vessel speeds | 17 | 5 |
| Today's traffic, vessels speed up in the deeper channel | **56** | 16 |
| Channel never deepened | 16 | 10 |
| Traffic back to 15,826 a year | 43 | 12 |
| Intended speeds cut 20% | 8 | 4 |
| 6-knot limit | 3 | 3 |

Read the ratios, not the metres. These futures use this autumn's low traffic, and the hindcast
already runs 13–39% under the recent survey.

**The 2025 deepening matters through speed.** In the shallower channel, large boats were held back
by the water depth. If they now run faster, retreat could be about three times larger. If they
do not, the deeper channel changes wake erosion little and reduces drawdown.

## Bank model check

```bash
python docs/validation/freshwater-bayou/bank_check.py work/
```

Four 3D passages in the canal as built (53 m wide, 3.7 m deep) drive the [bank model](bank-stability.md) for a year,
with 15,826 passages and published marsh soil. **Nothing was fitted.**

| | Retreat, m a year for one bank |
| --- | ---: |
| Model, ground above still water | 1.5 |
| Model, first metre below still water | 3.1 |
| Widths reported for 1967 and 1990 | 2.7 |
| Reported average, 1968–1992 | 3.8 |
| East bank survey, 1995–2001 | 3.0 (2.0–3.4) |

The size is right, which is encouraging. It is not proof, because the answer moves a lot with numbers nobody has measured here:

| Change | Above water | First metre below |
| --- | ---: | ---: |
| Erodibility divided by 3 | 0.0 | 1.1 |
| Erodibility times 3 | 7.4 | 8.8 |
| Critical stress 0.1 instead of 0.2 Pa | 2.2 | 3.4 |
| Critical stress 0.5 Pa | 0.8 | 2.2 |
| Flow stress 20% lower | 0.9 | 2.4 |

- **Erodibility is the weak point.** It comes from a general USDA relation, used here below the stresses it is usually applied to.
- **Vessel speeds are assumed:** 80% of what the canal allows, or the hindcast speed if lower. Fleet mix is assumed too.
- Short wakes are too fine for the 3D mesh, so this counts drawdown and return flow only. Wind, storms and rising sea level are left out.
- The canal kept its 1967 width for the year. Retreat should slow as it widens, and the later surveys were in a much wider canal.

**Best next measurement:** erosion tests (a jet or flume) on a few cores from the bank.

## Inputs

Each entry in [the case file](../wake_library/freshwater-bayou.json) states its evidence.

| Input | Value | Basis |
| --- | --- | --- |
| Width | 53 m at completion; 178 m by 1990 | [ME-13 report](https://www.lacoast.gov/reports/project/3890986~1.pdf) |
| Channel | 12 × 125 ft; since September 2025, 16 ft × 150 ft bottom | [LA DOTD](https://dotd.la.gov/media/eqpf15qh/omc-navigation-fact-booklet.pdf), [Port of Iberia](https://www.portofiberia.com/port-news/digging-deeper/), [PPL 36](https://www.mvn.usace.army.mil/Portals/56/docs/environmental/cwppra/PPL/PPL%2036/PPL%2036%20ME%20Package.pdf) |
| Early traffic | 15,826 lockages a year; year not stated | [Corps brochure](https://www.mvn.usace.army.mil/Portals/56/docs/PAO/Brochures/mermentau.pdf) |
| Traffic now | 1,845 lockages, 4 Sep–25 Dec 2026: 16.5 a day, about 6,000 a year | [Lock Wait, from Corps data](https://lockwait.com/locks/FB-41.html) |
| Wind | 10 kt mean | [Marsh Island Tower](https://www.windfinder.com/windstatistics/marsh_island) |
| Crew/supply boat size | 62.6 × 9.8 × 2.3 m | [Marine Log](https://www.marinelog.com/offshore/oil-gas/halimar-shipyard-delivers-crew-supply-vessel/) |
| **Vessel speeds** | 5–10 kt | **Assumed** |
| **Fleet mix, other sizes** | See file | **Assumed**, except the share without barges |
| **When traffic fell** | 2012–2026, straight line | **Assumed** |
| **Shelf depth beyond the cut** | 1.2 m | **Assumed** |

## Problems to know about

- **The records disagree.** 3.8 m/yr per bank for 1968–1992 implies about 175 m of widening by 1990;
  the reported widths give 125 m, or 2.7 m/yr. The widths were used. The survey stations may
  also sit where erosion is worst.
- **This was not a fully blind test.** The first run used a wrong rule that let the shallow shelf slow
  vessels in the deep cut. It was corrected after the results looked wrong. No setting was
  tuned to the later surveys.
- **Bounds cover input uncertainty only,** not whether the equations are right.
- The wake formula may understate long, shallow-draft boats. Its coefficients still need checking
  against the original paper.
- Storms, tidal scour through broken banks, salt stress and subsidence are absent. "Wind waves"
  means waves raised inside the canal only.
- Some "commercial" lockages list one barge each for operators that run crew and supply boats, so barge
  counts there may not mean barges.
- Two state reports (ME-04 monitoring 2011, TV-11b design) could not be opened by automated tools; only
  search extracts were used. They hold station tables and vessel counts and are worth reading by hand:
  [ME-04](https://lacoast.gov/reports/project/4048460~1.pdf),
  [TV-11b](https://lacoast.gov/reports/tc/tc2006-12-06-tab5e_TV-11b.pdf).

## Adding observed data

| You have | Put it here |
| --- | --- |
| AIS files | `python ais_passages.py AIS*.csv --gate=lon1,lat1,lon2,lat2 --output p.csv`, then add `--passages p.csv` |
| Lock logs | `traffic.points`: `[year, passages]` pairs |
| Cross-sections | `sections` and `shelf_depth` |
| Bank positions from imagery or survey | `checks` for tests; `calibrate` for one fitted width |
| Speed checks by radar or camera | `fleet[].speed`, in m/s through the water |
| Pressure gauge records at the bank | Compare with drawdown and wake height from `bank_erosion.py` |

The gate should cross the canal away from the lock, where boats run at normal speed.

**Most valuable first:** measured vessel speeds since the deepening, then two bank-toe pressure gauges
for two weeks. Speeds decide between the 17 m and 56 m futures. The gauges show whether wakes or
drawdown dominates.
