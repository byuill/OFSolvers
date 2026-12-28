# Bonnet Carré Spillway: flow and sand

Status, 28 December 2026. **Experimental.** There are two cases:

- **`opening-2011-surveyed.json`**: real ground, real river bed and measured 2011 flows. Use this one.
- `opening-2011.json`: the first version, with a straight, simplified river and an even floodway. Kept for comparison.

The water is well matched. The model brings in about half the sand that was measured, so do not use it for dredging volumes, local depths, scour or operating decisions.

```bash
pip install -r requirements-river2d.txt
python spillway.py run tutorials/bonnetCarre/opening-2011-surveyed.json results --cell 75 --speedup 48 --mixed --figure map.png
python spillway.py movie results opening.mp4
```

That takes about 10 minutes on two cores, or 4 to 5 with `--cell 100`.

![Speed and bed change on day 20](images/bonnet-carre-2011.png)

## Test on real ground, 2011 opening

The spillway flow is set to the 28 daily flows measured by USGS at US 61, so flow is an input here, not a result. The model works out how many bays that takes.
River roughness, lower-end level and weir coefficient were set by hand to suit the gauge at the structure. Cells of 75 m:

| | Observed | Skimming | Mixed (`--mixed`) |
| --- | ---: | ---: | ---: |
| Bays open to pass the measured flow, days 9–15 | 330 | 347 | 350 (all of them) |
| River at the structure, 27 May, ft NGVD | 22.3 | 22.0 | 21.9 |
| River at the structure, 9 May, ft NGVD | 22.0 | 23.1 | 23.1 |
| Sand into the floodway, million m³ | 4.9 | 0.64 | 2.2 |
| Share of the river's sand | 31–46% | 5% | 19% |
| Sand settled in the floodway, million m³ | 4.9 | 0.22 * | 2.0 |
| of that, within 2.5 km of the weir | much of it | 77% * | 99% |
| Sand past US 61, million m³ | 0.11 | 0.45 * | 0.20 |
| River bed below the spillway, million t | +9.1 | +7.8 | +4.8 |

\* These used the first sand setting for the floodway (see below).

**What the real ground settled.** On the even slope almost no sand stayed (0.02 to 0.09 million m³). The real floodway falls quickly from the weir into low ground and old sand pits. There the water slows and
the sand drops before the highway, as measured.

**One sand setting was changed after seeing a result.** The first run carried 0.89 million m³ past US 61. The model had used nearly the whole
floodway roughness to move sand. Most of that roughness is trees and uneven ground, which slow the water but do not move grains. Using the drag of flat fine sand (0.012 instead of 0.02) gave the 0.20 above, and
2.0 instead of 1.4 million m³ settled. So the highway number is no longer an independent test.

**The spillway makes the river drop its sand.** With the spillway kept shut (`--closed`), the river bed below it loses 4.7 million t in the model. With it open it gains 4.8 to 7.8. The river at the structure also stands about 2.4 ft higher on 27 May when shut.

**Still wrong: too little sand comes in.** Even with fully mixed water the model brings in 45% of the measured sand. The water over the weir would have to carry a bit more than twice the river's average sand. The upstream bend was the
main suspect. Adding its drift of sand toward the spillway bank raised the intake only from 2.0 to 2.2 million m³. What is left:

- Sand stirred up from the bank in front of the weir. The model treats that ground as firm. It would take about 3 m off all of it to supply the difference, so it cannot be the whole answer.
- Strong upward swirls at the bank edge, which need a 3D model.
- A river sand load that was higher near the bed than assumed.
- Mud counted in the measured volume.

**Grid.** Cells of 100 m gave 2.55 million m³ in, 1.6 settled and +3.3 million t in the river, with the first sand setting (75 m: 2.20, 1.4 and +4.8). So sand entry is good to about 15%, and the river deposit is less certain.

## The model

`river2d.py` solves depth-averaged flow with three sand sizes and a changing bed. `spillway.py` lays out the river, the strip of
bank in front of the structure (the batture), the bays, the floodway and the lake, then plays the opening day by day.

- **Bays:** 176 with crests at 17 ft and 174 at 15 ft (NGVD). Water over each follows the weir equation, less when the floodway side is high. Closed bays leak.
- **Sand:** carried, settled and picked up toward Engelund and Hansen's capacity. In the floodway only sand that has already settled can move again.
- **Skimming:** sand rides low in the river. By default only the clearer upper water climbs the bank and crosses the weir. `--mixed` sends average river water instead.
- **Bends:** water near the bed drifts to the inside of a bend and takes sand with it. `--bend 0` leaves it out.
- **Time:** `--speedup 48` lets one hour of flow stand for two days of bed change.

## The first, simplified version

Calibrated to the water only: floodway roughness, weir coefficient and river level were set to match the peak flow at the
gauge level. **No sand setting was fitted.**

Cells of 50 m:

| | Observed | Skimming | Mixed (`--mixed`) | Mixed, ground 4 ft lower at the river end, rougher |
| --- | ---: | ---: | ---: | ---: |
| Peak flow over the weir, m³/s | 8,950 | 8,740 | 8,700 | 9,040 |
| Average flow, m³/s | 6,010 | 6,730 | 6,690 | 6,930 |
| Sand coming down the river, million m³ | 11–16 (implied) | 13.1 | 13.1 | 13.3 |
| Sand into the floodway, million m³ | 4.9 | 1.1 | 2.7 | 2.8 |
| Share of the river's sand | 31–46% | 8% | 20% | 21% |
| Share of the river's water | 10–20% | 17% | 17% | 17% |
| Sand settled in the floodway, million m³ | 4.9 | 0.02 | 0.09 | 0.58 |
| River bed below the spillway, million t | +9.1 | +10.3 | +7.8 | +8.0 |

Cells of 100 m gave 0.8 and 2.8 million m³ into the floodway for the first two, so the skimming result still depends on the grid.

**What works.** Peak flow is close because it was fitted. The average flow leans on an assumed river hydrograph, so it is a weak test. The sand coming down the
river and the deposit below the spillway are real tests, and both come out close.

**What does not**

1. **Too little sand enters.** The real spillway took about twice its share of the river's sand. Here it takes slightly more than its share at best, and much
   less with skimming. The bars and bend beside the real structure stirred up extra sand. A straight channel has neither.
2. **Too much sand reaches the lake.** On an even slope from 12 ft down to 0, water runs fast enough to keep sand moving. Lowering the
   upstream ground by 4 ft, with roughness raised to keep the same flow, settled six times more sand, over half of it near the weir. That is still far short. So the real ground, with its pits and roads, matters a lot.

Real ground fixed the second problem and not the first.

## Checks

`tests/test_river2d.py` covers a dam-break wave, steady flow at Manning's depth, still water over an uneven dry-and-wet bed, free
and drowned weir flow, settling, the vertical sand profile, and sand and water budgets. Compressing time by 24 or 48 gave the same sand into
the floodway within 1%.

## Where the real ground comes from

`scripts/make_bonnet_carre_site.py` turns 30 tiles (1.6 GB) of the USGS CoNED 2022 1 m ground and river-bed model into `sites/bonnet-carre.npz` at 25 m.

- **Height datum:** the ground is on NAVD88 and the crests are on NGVD29. The shift here is −0.282 m, from NOAA's NCAT tool. Sinking ground could add about a foot of error.
- **Age:** the surveys behind it date from before and after 2011. Some 2011 sand is already in the ground, and some has been dug out since.
- **Outline:** the guide levees, highway line and lake edge were read off the ground map by hand.
- **River:** daily flow at Baton Rouge. The lower end rises and falls with the Belle Chasse gauge.
- The Corps' own survey pages refuse automated visitors, so its 2013 river survey was not compared.

To put your own survey on the simplified case, add `"survey": "bed.csv"` (x, y, z in metres, model axes, NGVD29).

## Limits

- One depth-averaged layer. No swirls, no mud, no waves, no salt or density effects.
- Real-ground case: lake level, river sand mix and which bays have which crest are assumed. All river bed below −3 m is taken as loose sand, though parts are hard clay. The river bed shifts by 2 m or more in the
  bends, which is probably too much. Each entry in the [case file](../tutorials/bonnetCarre/opening-2011-surveyed.json) states its evidence.
- The model ends 10.6 km below the structure. The measured river deposit covers 13 km.
- Simplified case: river inflow at the peak (44,000 m³/s) is what the reported flows add up to. The USGS peak at Baton Rouge was 40,500.
- Edges are stair-stepped, which traps a little sand along the guide levees.

## Sources

- [USACE 2023](https://saveoursoundms.org/wp-content/uploads/2024/01/U.S.-Army-Corps-BCS-EFH-Report-to-NMFS-Oct-16-2023.pdf): structure and floodway sizes
- [USACE, 2011 flood](https://www.mvn.usace.army.mil/Missions/Mississippi-River-Flood-Control/2011-Flood-Fight/): 330 bays, 316,000 cfs, dates
- [Visitor photos of the spillway gauge](https://pbase.com/septembermorn/bonnet_carre_spillway): 22 ft on 9 May 2011, four inches higher on 27 May
- [Nittrouer 2013](https://www.sedimentology.geo.ttu.edu/wp-content/uploads/2017/12/Nittrouer-2013.pdf): sand into the floodway, average flow, grain sizes
- [Allison and others 2013](https://ui.adsabs.harvard.edu/abs/2013JHyd..477..104A/abstract): deposit in the river
- [USGS, 2011 post-flood report](https://www.mvd.usace.army.mil/Portals/52/docs/SandT/Morphology-Potamology/2011-post-flood-report/Appd%20F-Sec2-3.pdf): river flows
- [USGS CoNED 2022](https://coast.noaa.gov/htdata/raster5/elevation/CoNED_NGOM2_DEM_2022_9562/): ground and river bed
- USGS gauges [300115090245000](https://waterdata.usgs.gov/monitoring-location/300115090245000/) (spillway at US 61), [07374000](https://waterdata.usgs.gov/monitoring-location/07374000/) (Baton Rouge), [07374525](https://waterdata.usgs.gov/monitoring-location/07374525/) (Belle Chasse)
