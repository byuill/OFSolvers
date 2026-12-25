# Towed barge feasibility, 24 December 2026

Question: can the solver built for riprap also carry a vessel hull? **Yes.** It has not
been shown to be accurate.

A raked barge 0.60 m long, 0.15 m wide and 0.05 m deep was moved at 0.55 m/s through still
water in a closed 3.0 × 0.8 × 0.15 m channel. The hull crossed a fixed grid of 259,200
cells with no remeshing. k–ω SST, two cores, about 40 minutes for 2.2 s.

![Water level around the barge](barge-wake.png)

Water rises ahead of the bow, drops along the hull and at the bank, and waves trail behind.
That is the expected pattern in a confined channel.

| At 2.0 s, beside the middle of the hull | Run | Schijf theory |
| --- | ---: | ---: |
| Drawdown | 3.9 mm | 2.9 mm |
| Return current | 0.10 m/s | 0.05 m/s |

**These should not be read as agreement.** Both values were still rising. The closed ends
reflect the start-up surge, visible at the right. Grid cells are 10 mm high, several times the
drawdown being measured. A real comparison needs absorbing ends, a longer channel, gradual
acceleration and much finer cells at the surface. Those are Phase 2 of the
[design](../../vessel-wake-solver-design.md). `make_barge.py` builds the case.
