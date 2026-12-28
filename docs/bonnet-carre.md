# Bonnet Carré Spillway: flow and sand

Status, 27 December 2026. **Experimental first version.** The structure and floodway have their reported sizes. The river is a
straight, simplified channel, because no survey has been loaded. Use it to see what matters, not for local depths, scour or operating decisions.

```bash
pip install -r requirements-river2d.txt
python spillway.py run tutorials/bonnetCarre/opening-2011.json results --cell 100 --speedup 48 --mixed --figure map.png
python spillway.py movie results opening.mp4
```

At 100 m cells that takes a few minutes on two cores. `--cell 50` took about 25 minutes.

## The model

`river2d.py` solves depth-averaged flow with three sand sizes and a changing bed. `spillway.py` lays out the river, the strip of
bank in front of the structure (the batture), the bays, the floodway and the lake, then plays the opening day by day.

- **Bays:** 176 with crests at 17 ft and 174 at 15 ft (NGVD). Water over each follows the weir equation, less when the floodway side is high. Closed bays leak.
- **Sand:** carried, settled and picked up toward Engelund and Hansen's capacity. In the floodway only sand that has already settled can move again.
- **Skimming:** sand rides low in the river. By default only the clearer upper water climbs the bank and crosses the weir. `--mixed` sends average river water instead.
- **Time:** `--speedup 48` lets one hour of flow stand for two days of bed change.

![Speed and bed change on day 20](images/bonnet-carre-2011.png)

## Test against the 2011 opening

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

Both point to the same need: the river survey and the floodway lidar.

## Checks

`tests/test_river2d.py` covers a dam-break wave, steady flow at Manning's depth, still water over an uneven dry-and-wet bed, free
and drowned weir flow, settling, the vertical sand profile, and sand and water budgets. Compressing time by 24 or 48 gave the same sand into
the floodway within 1%.

## Loading real ground

Add `"survey": "bed.csv"` to the case: x, y, z in metres, in the model's axes. x runs down the river from the upstream end of the
structure. y runs from the river's far bank to the lake. z is on the same datum as the crests (NGVD29). Points replace the simplified
ground wherever they reach. **Convert datums first:** newer surveys usually use NAVD88, and only 4 to 7 ft of water passes over the weir.

| Need | Where |
| --- | --- |
| River bed | [Corps 2013 multibeam survey](https://www.mvn.usace.army.mil/Missions/Engineering/Channel-Improvement-and-Stabilization-Program/2013MBMR/), by half mile. It was made after the 2011 flood |
| Floodway ground | Public lidar |
| Bays and flow by day | [Corps operation pages](https://www.mvn.usace.army.mil/Missions/Mississippi-River-Flood-Control/Bonnet-Carre-Spillway-Overview/Spillway-Operation-Information/) |
| Which bays have which crest | Corps drawings, not found yet. The model mixes them evenly |

## Limits

- One depth-averaged layer. No bend flow, no bars, no mud, no waves, no salt or density effects.
- The river's shape, sand mix, daily flows and lake level are assumed. Each entry in the
  [case file](../tutorials/bonnetCarre/opening-2011.json) states its evidence.
- River inflow at the peak (44,000 m³/s) is what the reported flows add up to. The USGS peak at Baton Rouge was 40,500.
- Edges are stair-stepped, which traps a little sand along the guide levees.

## Sources

- [USACE 2023](https://saveoursoundms.org/wp-content/uploads/2024/01/U.S.-Army-Corps-BCS-EFH-Report-to-NMFS-Oct-16-2023.pdf): structure and floodway sizes
- [USACE, 2011 flood](https://www.mvn.usace.army.mil/Missions/Mississippi-River-Flood-Control/2011-Flood-Fight/): 330 bays, 316,000 cfs, dates
- [Visitor photos of the spillway gauge](https://pbase.com/septembermorn/bonnet_carre_spillway): 22 ft on 9 May 2011, four inches higher on 27 May
- [Nittrouer 2013](https://www.sedimentology.geo.ttu.edu/wp-content/uploads/2017/12/Nittrouer-2013.pdf): sand into the floodway, average flow, grain sizes
- [Allison and others 2013](https://ui.adsabs.harvard.edu/abs/2013JHyd..477..104A/abstract): deposit in the river
- [USGS, 2011 post-flood report](https://www.mvd.usace.army.mil/Portals/52/docs/SandT/Morphology-Potamology/2011-post-flood-report/Appd%20F-Sec2-3.pdf): river flows
