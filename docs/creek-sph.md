# A steep step-pool creek

A made-up mountain creek: bedrock steps lined with boulders, pools between them, a thin cover of gravel in the hollows, and loose cobbles that roll when the water pushes hard enough. The water is SPH, so falls, plunging jets and splash need no mesh. The look was inspired by photos of the Merced River in Yosemite; it is not a model of that river.

```bash
python creek_sph.py terrain tutorials/creek/step-pool.json creek.png       # what it looks like, in seconds
python creek_sph.py run tutorials/creek/step-pool.json out                 # needs gcc
python creek_sph.py run tutorials/creek/step-pool.json out3 --flow 3       # another discharge
python creek_sph.py draw out out.png                                       # maps and profile
python creek_movie.py film out.mp4                                         # needs a run with "film": 30, and ffmpeg
```

![The creek](images/creek-sph-3d.png)

## The creek

| Feature | Value | Where it comes from |
| --- | --- | --- |
| Length and slope | 42 m at 8% | step-pool creeks are common from [3 to 30%](https://flore.unifi.it/bitstream/2158/256208/1/ESP1590.pdf) |
| Steps | 6, about 7 m apart, unevenly | step steepness over slope is near 2; natural creeks sit [between 1 and 2](https://earthref.org/ERR/68349) |
| Width | about 5.4 m at the steps, wider in pools | set |
| Boulders | 6 on each step, 95 scattered, 4 blocks up to 2.8 m | set from the photos; they never move |
| Gravel | 32 mm, about 6 cm thick over 40% of the bed | bare rock elsewhere |
| Cobbles | 2,200, from 9 to 26 cm | placed mostly on the gravel |

Everything comes from one `seed`, so the same settings give the same creek, and another seed gives another creek.

## Results

RESULTS

![Depth, speed, gravel and cobbles at 2.5 m3/s](images/creek-sph.png)

## Checks

| Check | Result |
| --- | --- |
| Plain flume at 5%, 0.5 m²/s | depth 0.177 m and speed 2.94 m/s, against 0.171 and 2.92 by the log law (6 cm particles) |
| Same flume with the friction switched off | energy lost to numerics is under 1 cm per metre |
| When cobbles start to move | Shields number near 0.05: 5% move at 0.043, all at 0.056 (10 cm stones) |
| Average speed in the creek | CHECKSPEED |
| Water in and water out | CHECKFLOW |

The field formula is [Comiti and others (2007)](https://www.umt.edu/wilcox/documents/publications/comiti-etal2007-jhydrol.pdf), fitted to step-pool creeks. It uses the size that 84% of the bed is finer than, which here is about CHECKD84 m because of the boulders.

`tests/test_creek_sph.py` repeats the flume and cobble checks.

## How it works

- **Water** is weakly compressible SPH. It enters through a slot low in the upstream pool at the set flow, and falls off the downstream end. Pools start at about running level.
- **Rock** is a height map. Grains that fill a cell only partly keep slopes smooth.
- **Friction** follows the log law, rougher over gravel than over rock.
- **Gravel** is a thickness on a map, moved by the Wong and Parker (2006) formula, pushed downhill on slopes and held back where rock shows through or cobbles cover it.
- **Cobbles** are single balls. A resting one stays until drag and lift beat its grip. Then it rolls, slides and hits others, and pushes back on the water.

## Limits

- The creek is synthetic. Nothing here has been compared with a real one, beyond the published formulas above.
- Water on the steps is only 3 to 5 particles deep, so falls are coarse.
- Air is left out. Real pools at the foot of a step are full of bubbles, which soften the jet.
- Runs cover about a minute. That shows what starts to move, not how the bed settles over a flood.
- Cobbles are round and too small for the water to flow round one by one, so their wakes are missing. Boulders and rock never move or wear.
- No gravel comes in from upstream unless `gravel.feed` (kg/s) is set.
