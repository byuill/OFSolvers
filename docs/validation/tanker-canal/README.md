# Tanker in a narrow canal: sinkage against model tests

27 December 2026. **Mixed result: close at the highest speed, well short at the lower two.**

Gourlay and others published midship sinkage of a KVLCC2 tanker model in rectangular canals
([paper, Figure A1](https://www.perthhydro.com/pdf/Gourlay2016DifferentWidths.pdf)). This uses the
self-propelled tests with canal width 2.5 × beam and depth 1.35 × draft. Values were read by eye from the
figure, so allow a few percent.

| Speed (depth Froude number) | Measured sinkage / length | Solver | Difference |
| --- | --- | --- | --- |
| 0.186 | 0.0018 | 0.0010 | −43% |
| 0.248 | 0.0033 | 0.0027 | −20% |
| 0.311 | 0.0060 | 0.0059 | −2% |

**Why it may differ**

- The hull is a stand-in with the same length, beam, draft, block coefficient and about the same waterplane
  area. Its stern is blunter, and drag was unrealistically high, so drag was not compared.
- The mesh is coarse: water-surface cells were 0.35 m high at ship scale, against 0.55 m of measured sinkage at the
  lowest speed. One mesh was used, with no refinement check.
- The solver raised the water ahead of the ship by 0.6 to 0.8 thousandths of its length at the lower two speeds. The missing
  sinkage is about the same size. The tests used a 30 m canal section inside an 88 m tank, which may not
  hold such a rise. The model's ends could also be the cause.
- The last correction to sinkage was added to the reported value.

**Meaning.** Do not rely on sinkage at modest speeds yet. The water-level fall along the bank is measured
from the raised level ahead, and agrees better with theory. Next: repeat with a finer mesh and a longer
canal ahead, then with a measured drawdown record.

Rebuild the cases with `python docs/validation/tanker-canal/make_cases.py FOLDER`.
