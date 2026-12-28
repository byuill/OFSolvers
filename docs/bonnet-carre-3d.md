# Bonnet Carré in 3D: the bend, the bank and the weir

Status, 28 December 2026. **Experimental.** The [2D model](bonnet-carre.md) brings in about half the sand measured in 2011. These two 3D models ask why.

1. **River, bank and weir line** (`weir3d.py`, `river3d.py`): 11 km of real river bed from above the bend to past the weir. Steady OpenFOAM flow with swirl, then three sizes of sand carried through it. The bed can change day by day.
2. **Close-up of the bays** (`bay3d.py`): half a low bay, a pier and half a high bay with a free water surface.

```bash
source scripts/openfoam-env.sh          # after scripts/setup-openfoam-ubuntu.sh
python weir3d.py surface tutorials/bonnetCarre/opening-2011-surveyed.json reach    # 2D water level on a peak day
python weir3d.py flow reach --cell 50 --layers 16 --steps 800
python weir3d.py sand reach
python weir3d.py draw reach reach.png
python weir3d.py evolve reach && python weir3d.py movie reach bed.mp4               # use a copy of the folder
python bay3d.py run bay && python bay3d.py sand bay
```

On two cores: 5 minutes for the water level, 3 for the flow at 50 m, 25 for the changing bed, 25 for the bays.

![Depth, flow, and a slice through the river, bank and weir](images/bonnet-carre-3d.png)

## Answers

The day is 19 May 2011: 40,500 m³/s in the river, 8,750 over the weir. "Richness" is the sand in the water over the weir divided by the river's average.
The measured 31–46% of the sand in 16% of the water means a richness of 1.9 to 2.9.

| | Cells of 50 m | 25 m |
| --- | ---: | ---: |
| Firm bank | 0.24 | 0.24 |
| Firm bank, swirl taken out | 0.24 | 0.23 |
| Firm bank, half as much mixing again | 0.28 | |
| Bank made of loose sand | 3.5 | 1.7 |

**Swirl is not the answer.** Taking it out changes nothing on that day. Water does turn up the bank, but the river's sand falls out on the underwater slope before it gets there.

**The slope builds up, and that helps some.** Run on for 29 days at this flow (as much water as the whole opening), the slope below the bank rises about 3 m, and the sand
taken by the spillway goes from 5% of the river's to 13%. In all 1.3 million m³ goes over, against 4.9 measured. With swirl taken out it is 1.7 million (30% on the last day), so the total is uncertain by at least that much, and swirl still does not help. The river bed down to 4.6 km gains 7.7 million m³ (about 12 million t), against 9.1 million t measured over 13 km.

**The weir lets sand through.** In the close-up, 86 to 95% of grains reaching the structure cross it. The sill holds back part of the coarse sand moving right at the bed.

**Loose sand on the bank would be about enough.** The water crossing the bank is fast and shallow. If it can pick up the ground there, it carries about as much sand as was measured (richness 1.7 to 3.5, against 1.9 to 2.9). So the likeliest source is sand that was
already lying at the river's edge and in front of the weir. The shortfall of about 3.6 million m³ is some 4 to 5 m off the whole bank.

**Two surveys do not show that loss, and do not rule it out.** `scripts/compare_bank_surveys.py` compares the USGS ground map issued in 2008 (surveyed earlier) with the 2021 lidar. The bank is 0.2 to 0.6 m *higher* in 2021. Floods with openings in 2016, 2018, 2019 and 2020 came in between and could have refilled it. The first
200 m behind the weir is 0.4 m lower. So some of the measured sand may have been moved within the floodway rather than brought from the river.

A USGS study points the same way: more sediment settled in 2011 than came in suspended in the water, and it matched river-bed material up to 4 km from the structure.

**What would settle it:** a survey of the bank from just before and just after an opening, or borings in front of the weir.

## The bays

| Flow for the strip, 25 m³/s | |
| --- | ---: |
| River level in front of the weir, m NAVD88 | 6.44 |
| Same, 2D model | 6.47 |
| Weir coefficient, US units | 3.1 (2D model: 3.4) |
| Share through the low bay | 62% (formula: 61%) |

The crest block (3 m long, square) and pier (5 m) are assumed, because no drawing was found. That alone can move the coefficient by 10%. Crest heights and bay width are the reported ones.

## Checks

`tests/test_river3d.py` and `tests/test_weir3d.py`: every cell closed, sand profile against Rouse's, no sand lost, and the swirl-free flow keeps its water.

## Limits

- The water surface comes from the 2D model and is held still. Waves, boils and eddies come and go in the real river; here only their average mixing counts.
- Sand sizes, and van Rijn's pick-up formula, are assumed. It gave about three times the river's likely sand, so pick-up was scaled down for the changing bed. Richness does not depend on that scale.
- The loose-bank result depends on the grid (3.5 against 1.7). Read it as "about enough", not as a number.
- The changing bed has no clay and no slumping of steep slopes. It digs more than 20 m at the upstream cut and over 6 m on the outside of the bend, which is too much. That should bring the weir more sand, not less.
- Sand rolling along the bed is left out. By van Rijn's formula it is small for sand this fine.

## Sources

- [Nittrouer 2012](https://www.nature.com/ngeo/journal/v5/n8/pdf/ngeo1525.pdf): sand share. [Illinois summary](https://news.illinois.edu/spillways-can-divert-sand-from-river-to-rebuild-wetlands/): inside of the bend, next to a sandbar
- [Kroes and others 2023](https://www.sedhyd.org/2023Program/1/68.pdf): USGS sediment balance for 2011, 2016 and 2019
- [Allison and others 2013](https://ui.adsabs.harvard.edu/abs/2013JHyd..477..104A/abstract): river deposit
- USGS ground maps: addresses in `scripts/compare_bank_surveys.py`
