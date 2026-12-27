# Tanker in a narrow canal: sinkage against model tests

27 December 2026. **Sinkage is within 8% at all three speeds**, after a fault in the model's ends was fixed.

Gourlay and others published midship sinkage of a KVLCC2 tanker model in rectangular canals
([paper, Figure A1](https://www.perthhydro.com/pdf/Gourlay2016DifferentWidths.pdf)). This uses the
self-propelled tests with canal width 2.5 × beam and depth 1.35 × draft. Values were read by eye from the
figure, so allow a few percent.

| Speed (depth Froude number) | Measured sinkage / length | Solver | Difference | Before the fix |
| --- | --- | --- | --- | --- |
| 0.186 | 0.00182 | 0.00178 | −2% | −43% |
| 0.248 | 0.00333 | 0.00345 | +4% | −20% |
| 0.311 | 0.00602 | 0.00651 | +8% | −2% |

**What was wrong.** The old model fed in a steady stream at one end. That held a false rise in the water ahead of the
ship, so the hull floated too high. The ends now hold the still-water level and let waves out. The good result
at the highest speed before was partly errors cancelling.

**What still limits this**

- The hull is a stand-in with the same length, beam, draft, block coefficient and about the same waterplane
  area. Its stern is blunter, and drag was unrealistically high, so drag was not compared.
- Mesh: at the middle speed, cells 1.3 times finer in every direction gave the same sinkage to within 0.1%. The other speeds
  were not refined.
- The last correction to sinkage was added to the reported value. At the lowest speed it was 13% of the total, from one attitude.
- One ship, one canal shape and one source of measurements.

Rebuild the cases with `python docs/validation/tanker-canal/make_cases.py FOLDER`.
