# Bank stability and toe erosion

Status, 27 December 2026. **Experimental.** Checked against exact solutions, not against a real bank or the
BSTEM spreadsheet itself.

This works in the manner of the USDA's Bank Stability and Toe Erosion Model (BSTEM), but it is written from the published
equations and is a separate program. The main difference is time: it follows the water levels of the flow models
in their own time, from the seconds of a passing vessel to days of tide.

Open **Bank stability** in the [desktop app](../GUI_README.md), or run a file:

```bash
pip install -r requirements-vessel.txt
python bank_stability.py run tutorials/bankStability/tidal-bank.json bank-results --figure bank.png
python bank_stability.py movie bank-results bank.mp4
```

## What it works out at each water level

1. **Water in the bank.** The water table lags behind the channel, at a pace set by `conductivity` and `drainable`.
   A vessel's drop in level is far too quick for clay to drain, so the bank briefly loses its support.
2. **Wear.** The face wears where the stress is above the soil's critical value: rate = k (stress − critical).
   With `erodibility` 0, k comes from the USDA relation k = 1.62 τc^−0.838, in cm³/N s.
3. **Safety factor.** The lowest value over straight sliding planes, deep curved slides (Bishop's simplified method) and undercut blocks.
   It counts cohesion, friction, pore water, suction, the push of the channel water, roots, a tension crack and
   a load on top.
4. **Falls.** Below 1 the block falls, the face takes its new shape, and the search starts again.

## Where the water levels come from

| Source | What it uses |
| --- | --- |
| `levels` | A table of time, level and stress |
| `csv` | Time, level, and stress in Pa. Write "hours" in the time heading for hours, or "current m/s" in the third for speed |
| `vessel` | A finished vessel run: level and bank stress as the hull goes by, then still water for `gap` seconds |
| `tide` | A finished run with a tide: the tidal day, plus `per_day` vessels, each with the 3D result of the nearest stage |
| `lock` | Levels of a finished lock run: `ahead`, `astern` or `chamber` |
| `openfoam` | Level and speed at one spot from every saved time of any OpenFOAM case with a free surface |

A 3D run lasts minutes, so `repeats` plays the record again and again. `each` multiplies the wear only, not the
water table or the safety factor. For example, 30 plays of a tidal day with `each` 12 stand for about a year of wear.

**Use the new shape on the Vessels page** sends the bank back, so the next flow run uses it.

## Checks

| Check | Result |
| --- | --- |
| Critical height of dry upright and sloping banks (Culmann) | within 1% |
| Published one-layer safety factor equation, with different levels in bank and channel | within 0.2% |
| Fully drowned bank against its weight in water | within 1% |
| Curved slides against Taylor's stability numbers | within 1% with no friction; up to 3% low at 45–60°, up to 9% low on steep banks with friction |
| Curved slide on the 2:1 ACADS test slope (published answer 1.00) | 0.98 |
| Undercut block | within 2% |
| Quick search against trying them all | within 1% for planes, 2% for curves |
| Water table under a daily tide, fading inland | within 6% |
| Wear of upright and sloping faces | within 1% |

## Example: tide and barges together

`tutorials/vesselWake/barge-tide.json` gives a tidal day with four 3D barge passages. With ten barges a day, the canal's own 1 in 2.5
bank had a lowest safety factor of 1.8. A much steeper bank of the same soft soil swung between about 1.2 and 1.7 with the tide,
and dropped to 1.02 as a barge passed at low water. Straight planes alone would have said 1.35. The steep bank used
stresses from the gentler canal, so treat it as an illustration.

## Limits

- **Soil values decide the answer.** Strengths offered are medians from a USDA report. Critical stresses and the marsh soil
  are placeholders. Test your site before using results for a decision.
- Curved slides are parts of circles. A thin weak layer can guide a slide along another shape, which is not searched for.
- A slide that passes under the bed is reported, but the bank is not redrawn for it. Results after that are less certain.
- `firm` sets how deep curved slides can go below the bed. In soft ground it can change the answer a lot.
- Turning `curved` off leaves straight planes only, as in BSTEM. In the checks above, that gave safety factors 4 to 36% too high.
- Pore pressure does not react to the quick change in load during a fast drop in level. That is usually cautious.
- Fallen soil is taken away at once. In reality it can protect the toe for a while.
- The bed does not change. Seepage does not carry soil. Waves are only those in the flow run.
- Lock runs give the water level but no bank stress.
- Forces are per metre of a long, straight bank.

## Sources

- [USDA-ARS, Bank Stability Model](https://www.ars.usda.gov/Research/docs.htm?docid=5044)
- [USDA-ARS NSL Report 77](https://www.ars.usda.gov/ARSUserFiles/60600500/NSL%20Report%2077-Final.pdf), section 3: equations, erodibility relation and strength table
- [Safety factor equation and site values at Goodwin Creek](https://uwe-repository.worktribe.com/OutputFile/1007573)
