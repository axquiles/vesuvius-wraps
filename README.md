# AxWraps

*Called `vesuvius-wraps` until version 1.1.0. The old address and the old command still work.*

**Which wrap is every papyrus line of a scroll on?** One consistent answer for the whole scroll, computed from the surface
predictions that are already published, on a desktop PC. No training, no hand annotations, and nothing to look up in the scan
first: the axis and the winding direction are measured too.

![A slice of PHerc. 139 with every line in the colour of its wrap, and the framed corner with the numbers](docs/section.jpg)

*One slice of PHerc. 139. Eight colours take turns, so neighbouring wraps always differ, and a sheet keeps its colour all the way round.
Right: the framed corner, with the numbers.*

| command | what you get |
|---|---|
| `number` | the wrap number of every line of the surface prediction, in one file |
| `sheets` | one flattened tifxyz surface per wrap, ready for VC3D and for ink detection |
| `export` | inputs for the [spiral fit](https://github.com/ScrollPrize/villa/tree/main/spiral-fitting): a `winding_inference` store, relative windings as VC3D point collections, the umbilicus and the winding direction |
| `check` | the places where a traced surface (tifxyz: by hand, automatic, anybody's) moves to another sheet, and whether it is the surface or the numbering that is wrong |
| `join` | one count out of several: what other programs say about the same scroll goes into the same global problem, and everything is solved again |
| `draw` | slices like the one above |

## Results

### Against the wraps counted by hand in Scroll 1

The team's own annotations of PHerc. Paris 4, used only to measure: points on neighbouring sheets with their wraps counted by a person
(`relative_windings.json`, `abs_winding.json`), points marked as lying on the same wrap (`same_windings.json`), and 5,640 surface patches traced
and verified by hand (1,810 cm²), each of them a piece of one single sheet. One run over 3,072 slices, 8192 to 11264:

| share that is right | all 3,072 slices | 8192-9216 | 9216-10240 | 10240-11264 |
|---|---|---|---|---|
| neighbouring wraps are one apart | **93.1%** (823 pairs) | 96.3% | 94.5% | 86.5% |
| any two points of a group | **94.1%** (7,150 pairs) | 96.9% | 93.2% | 77.5% |
| the same, at most one off | **99.2%** | 100.0% | 98.8% | 94.6% |
| points marked as one wrap, on the main wrap of their group | **93.4%** (3,513 points) | 97.0% | 99.8% | 88.5% |
| hand-traced patches: area on one single wrap | **77.4%** (1,810 cm²) | 80.3% | 76.2% | 77.7% |

90% intervals of the first column, over groups and patches: 90.6 to 95.1, 90.4 to 96.5 and, for the patches, 75.8 to 78.9.

Slices 8192-9216 were looked at while the method was being fixed; the others were numbered when it was finished. The last thousand is harder,
part of it is crushed. Counting is safe across many wraps and goes wrong locally: where two sheets are glued, or the prediction has a hole, the
number of the sheets around it is one off, and a long sheet that passes there changes number. That is what the last row shows.

[`bench/paris4.py`](bench/paris4.py) prints all the numbers of the next section, for any wrap file.

### Next to sheetwalk, and together with it

[sheetwalk](https://github.com/musicowololo-source/sheetwalk) (24 December 2026) has the same aim, gets there by another route, and has done many more
scrolls: 21, with a confidence at every point. Below, its published count of PHerc. Paris 4 (release scrolls-1.1.0) and ours, asked at the same
places of slices 8192-11264:

| places where both have a number | AxWraps | sheetwalk | difference |
|---|---|---|---|
| any two points of a hand-counted group (6,509 pairs) | 94.4% | 93.5% | +0.9 (-1.5 to +3.2) |
| neighbouring wraps (735 pairs) | 93.1% | 93.3% | -0.3 (-2.3 to +1.7) |
| points marked along one sheet, on the main wrap of their sheet (3,335 points) | 93.8% | 94.8% | -1.0 (-3.6 to +1.3) |
| points on 700 hand-traced patches, on the main wrap of their patch (25,231 points) | 87.1% | **91.9%** | -4.8 (-5.9 to -3.9) |
| all those points: how many have a number | **97% to 99%** | 92% to 94% | |

In brackets, 90% intervals over groups, sheets and patches. At the places that were counted by hand the two are equally good. sheetwalk keeps a large piece
of sheet on one number more often; ours numbers more of the papyrus. Both were developed while looking at a part of this region (ours at 8192-9216,
sheetwalk at 8448-11520).

Two programs that work differently seldom make the same mistake, so the best answer is to ask both:

| the 6,509 pairs again | share of the pairs | right |
|---|---|---|
| both programs say the same | 92.9% | **97.9%** (96.4 to 99.0) |
| the same, and sheetwalk is at least 80% sure of both points | 90.0% | **98.8%** (97.7 to 99.7) |
| they differ | 7.1% | ours 49.0%, sheetwalk 36.1% |

`join` makes one count out of the two. Every ray of the other program that crosses two of our lines says how many wraps lie between them, and the
neighbouring pieces that it puts on one wrap should have the same number here. All of that goes into the global problem (step 4 below) next to what is
seen in the prediction, and everything is solved again. Where one of the two goes wrong, the other one and everything around the place outvote it. The
same points again:

| places where all three have a number | AxWraps | sheetwalk | **joined** |
|---|---|---|---|
| any two points of a hand-counted group (6,509 pairs) | 94.4% | 93.5% | **95.1%** |
| neighbouring wraps (735 pairs) | 93.1% | 93.3% | **94.6%** |
| points marked along one sheet, on the main wrap of their sheet (3,335 points) | 93.8% | 94.8% | **98.0%** |
| points on 700 hand-traced patches, on the main wrap of their patch (25,231 points) | 87.1% | 91.9% | **93.0%** |
| all those points: how many have a number | 97% to 99% | 92% to 94% | 97% to 99% |

The gain is in following a sheet: along the marked sheets +4.2 points over ours (90% interval +2.1 to +6.5) and +3.2 over sheetwalk (+1.6 to +5.0),
on the hand-traced patches +5.9 (+5.0 to +6.9) and +1.1 (+0.8 to +1.4). Between two hand-counted points the joined count is as good as ours
(+0.7, -1.3 to +2.6) and a little better than sheetwalk (+1.5, +0.4 to +2.7). How much the other count weighs was chosen on slices 9216-10240.
On the other 2,048 slices alone, the four rows are 94.5%, 93.8%, 97.8% and 93.6% joined, 94.6%, 92.8%, 93.2% and 87.4% ours, 92.7%, 92.6%, 94.1%
and 92.8% sheetwalk.
[`bench/paris4.py --sheetwalk --joined`](bench/paris4.py) prints all of this.

The picture shows what those points hardly see. A hand-counted group is a line through many wraps, or a stretch of one sheet. On the way round the
whole scroll the small mistakes of our count add up: with one single correspondence for a whole slice, 42%, 28% and 33% of our patches have the joined
number (slices 8600, 9700 and 10700), and long stretches are one to four wraps away. Of what sheetwalk sees, 97%, 95% and 96% has it. So over long
distances the joined count follows sheetwalk, and it numbers as much of the papyrus as ours.

![A slice of PHerc. Paris 4: where each count, alone, differs from the joined one](docs/join.jpg)

*Slice 8600 of PHerc. Paris 4: how far each count, alone, is from the joined one. Grey: the same number. sheetwalk is drawn where its rays cross a line.*

### As the first input of the spiral fit

The spiral fit wants a `winding_inference` store, which normally takes a neural network *and* an earlier fit of the same scroll. `export`
writes it straight from the wrap numbers. Below, fits of slices 8256-9152 of PHerc. Paris 4, all from scratch, with the same settings, 10,000 steps
and **no human geometry at all** (no traced patches, no annotated points). They differ only in what tells them how the wraps are spaced, and are
measured against the hand annotations that none of them was given:

| what tells the fit how the wraps are spaced | wraps between any two points | between neighbours | points on the same wrap | hand-traced patches: area on one wrap (patches entirely on one) |
|---|---|---|---|---|
| `grad_mag`, the usual mode for a first fit | 44.0% (40.0 to 50.2) | 92.8% | 96.0% | 35.8% (9.9%) |
| `grad_mag` and the published automatic fibres | 29.1% (26.6 to 32.4) | 82.4% | 72.4% | 38.7% (0.9%) |
| the published `winding_inference` of the team's network | 49.9% (42.2 to 59.1) | 93.4% | 95.6% | 49.5% (20.2%) |
| **`axwraps export`**, numbered over 3,072 slices | **69.3%** (63.0 to 76.8) | **95.2%** | **97.3%** | 47.4% (12.6%) |

Share of exact answers; in brackets, 90% intervals over the 31 groups of annotations. Against the network: +19.3 points between any two points
(+10.4 to +27.1), +1.9 between neighbours (+0.2 to +3.6), and -2.2 on the patches (-4.4 to +0.2), a tie. So the numbers count better over many
wraps, and follow a single sheet as well as the network does. The published store was not made from scratch: the network was trained on this scroll
among others, and its rays start from an earlier 30,000-step fit with 4,610 hand-verified patches (it says so in its `manifest.json`). The numbers
use neither. 10,000 steps are a third of the default length: in a longer fit the fibres may help more than they do here.

### Sheets, next to the published ones

`sheets` wrote wraps 38 to 47 of PHerc. 139 (slices 4608-5632, 9.6 mm of scroll, up to 77 mm of papyrus per wrap) from the surface prediction
alone, in two minutes. Below, two of them next to the published surfaces of the same wraps, all drawn on the same grid (height, position along
the wrap). The published w041 and w042 cross the gap from one sheet to the next and end up showing the same papyrus, hole by hole. Ours stay on
two different sheets.

![Papyrus on two published surfaces and on two of ours, with the slice through all four](docs/sheets.jpg)

*Top: slice 4940, straightened along wrap 41 (heights exaggerated). Below: the scan on each surface. The bar under each strip is the wrap that
the numbering gives: blue 42, orange 41.*

`check` finds these places by itself (that w045 and w046 repeat a sheet and leave the real one out was already known, see the credits). On the 37
published hand-traced surfaces that cross these slices (w023 to w059), 86% of the area is on one
single wrap each. Most of the rest is in seven neighbours, which move to the next sheet and stay there. The last column says how much of the
border of the zone crosses an empty gap, where only a surface that really changes sheet can be.

| surface | on its main wrap | on another one (grid points) | the border crosses a gap |
|---|---|---|---|
| w040 | 76% | +1: 3,972 | 82% |
| w041 | 57% | +1: 7,835 | 93% |
| w042 | 51% | +1: 8,945 | 88% |
| w043 | 50% | -1: 5,237 and 4,382 | 87%, 71% |
| w044 | 52% | -1: 4,951 and 4,385 | 80%, 75% |
| w045 | 80% | -1: 3,454 | 93% |
| w046 | 75% | +1: 4,242 | 88% |

Two checks that do not use the numbers at all say the same:

* **The surfaces themselves.** w041 and w042 lie on top of each other in 76% of the area they share, w045 and w046 in 58%. Two wraps cannot
  be in the same place. Among our ten sheets it happens in 0.3%, against 17.7% in the published ones.
* **The ink.** The published surfaces w041 to w044 and our sheets were read with the public ink models `reader-v3` and `reader-v4`. Where the
  published surface is on its own wrap, the letters agree (correlation 0.91 to 0.95). In the zones marked by `check` they are other letters
  (0.02 to 0.24), and they agree again (0.93 to 0.95) with our sheet of the wrap where `check` says that the surface is.

![The same letters on the wrap where check says that the surface is](docs/ink.jpg)

### Winding direction

"No automated method determines it: it is read off the CT data by a person in VC3D"
([spiral fit tutorial](https://scrollprize.org/tutorial_spiral)). Here it is measured, and the program says when the answer is not clear.
Tried on 28 scrolls (256 slices at mid height; 1,024 for PHerc. 139 and 3,072 for PHerc. Paris 4), it gives a clear answer in 12. For ten of them
the open data catalogue has the direction, and all ten agree: PHerc. 9B, 139, 175A, 211, 306B, 800, 841, 1447, MAN B and Paris 4. The other two
are not in the catalogue: PHerc. 332 (`ACW`) and PHerc. 1203 (`CW`), one of the 13 Grand Prize scrolls. In the other 16 the program says that it is not clear, and it is right to say
so: there its best guess is no better than a coin.

### Cost

An Intel i9-10900 desktop with 31 GB of memory and a GeForce RTX 5070 Ti, busy with other work at the same time, with the prediction already
downloaded:

| region | patches | with the graphics card | without it |
|---|---|---|---|
| PHerc. 139, 1,024 slices | 0.95 million | 2 minutes | 29 minutes |
| Scroll 1 (PHerc. Paris 4), 3,072 slices | 6.5 million | 24 minutes | not measured |

Only the global solution (step 4 below) uses the card, and it finds it by itself. The first run streams the prediction, which can take longer than the
numbering.

## Quick start

```sh
pip install git+https://github.com/axquiles/AxWraps        # Python 3.10+, tested on Linux

# 1. number a region: here 1024 slices of PHerc. 139
axwraps number --scroll PHerc0139 --z 4608 5632 -o wraps.npz

# 2. check surfaces against it: any tifxyz folder, or a folder full of them
axwraps check wraps.npz path/to/surfaces -o maps/

# 3. write the inputs of the spiral fit
axwraps export wraps.npz spiral-inputs/

# 4. write our own sheets, one per wrap
axwraps sheets wraps.npz sheets/ --wraps -21 -20 -19 -18

# 5. solve it together with another count of the same scroll, for instance the one that sheetwalk publishes
axwraps join wraps.npz path/to/sheetwalk/PHerc0139 -o joined.npz

# 6. look at it
axwraps draw wraps.npz 5120 slice.png --side-by-side --level 2 --scale 0.25 --scan https://vesuvius-challenge-open-data.s3.amazonaws.com/PHerc0139/volumes/20250728140407-9.362um-1.2m-113keV-masked-fast-q1-c64-v0.3.2.vcd3d.zarr
```

* `--scroll` works today with the 36 scrolls of the open data bucket that have a published `surface-m7` prediction, and streams only what
  it needs. Without `--z` the whole scroll is numbered.
* `--surface PATH_OR_URL` takes any other binary surface prediction (zarr v2, or v3 with `vc-delta3d`), so better predictions can be used the
  day they appear.
* `--flat` is for flat fragments, stacks of layers that never go round.
* The numbers are relative: the origin is arbitrary. `sheets --offset` shifts the names to match an existing numbering.

## How it works

1. **Patches.** The prediction is cut into cells of 32 voxels. In each cell, every connected piece is a small, nearly flat patch of one
   sheet.
2. **Relations.** Two patches that touch across the face of a cell are on the same sheet. Leaving a patch along its normal, the first
   line met is on another sheet, usually the next one, sometimes a few wraps further when the prediction misses one in between.
3. **Which way is out.** Not "away from the axis", which is wrong in crushed scrolls, where the sheets of a lobe run along the radius. Two
   things are measured instead. The *depth* of a point is the number of lines that have to be crossed to leave the scroll by the easiest
   straight way: out is where it gets less deep. In the core, where a few lines missing on one side are enough to shift the deepest
   point by ten wraps, the *bend* of the sheets decides: they always curve around the centre, so the normals that point out open like a fan.
   The axis is the place that the sheets around it bend away from.

   ![Depth in four scrolls: round, squashed, flattened and folded, with the axis found in each](docs/depth.png)

   *Depth (blue, from the outside to the core) and the axis that was found (orange ring), from the surface prediction alone.*
4. **One global problem.** Every relation is a constraint on the difference of two numbers. Many are wrong: sheets that are glued, layers
   that peel off, holes. A robust solution (least absolute violations, over millions of patches at once) lets the wrong ones lose against
   the many paths that go around them. This is what following a surface locally cannot do. Then the numbers are rounded and polished one
   patch at a time. The confidence of a patch is the share of its relations that hold. `join` adds the relations of other counts here, with half
   the weight of our own (`--weight`), whatever the number of their rays.
5. **Winding direction.** Going once around the axis along a sheet, the count goes up by one, or down by one. The region is solved both
   ways: with the wrong sign every sheet that goes round arrives two wraps off, so many more relations break. The wrong one has to cost at
   least 0.25% more, and 3.5 times the noise of that difference (measured over blocks of 128 voxels). Otherwise the program says that the
   direction is not clear.
6. **Sheets.** For every wrap, the radius seen in the data as a function of height and angle, with the unseen parts filled in the shape of
   the wraps next to them, then flattened as rigidly as possible.
7. **Who is wrong?** When a surface changes number, either the surface or the numbering has moved to the next sheet. A surface that really
   goes from one sheet to the next has to cross the gap between them; when only the numbering is wrong, it never leaves the papyrus.
   `check` follows the surface across the border and reports it.

## Limits

* **It sees what the prediction sees.** Where two sheets are glued for a long way, or many lines are missing, the number can be one off on one
  side. `confidence` marks the doubtful patches.
* **Alone, it drifts on the way round.** Straight through the wraps the count is safe, but in a crushed scroll the numbers of two sides can be some wraps
  apart: see the picture of `join`, which is what helps.
* **Size of the region.** The longer the better: a sheet that is glued to its neighbour here is often free a few millimetres above. Give it 1,024
  slices or more, 3,000 if the scroll is crushed. The numbers of the first and last hundred slices rest on fewer relations.
* **Winding direction in crushed scrolls.** Few sheets can be followed all the way round, so it may stay unclear. `--sense` gives it by hand.
* **`check` compares, it does not decide alone.** With a small region or a poor prediction the numbering can be the one that is wrong. That is
  what the verdict of every zone is for: *the surface moved*, *doubt the numbering*, or *unclear*.
* **`sheets` fills what it does not see** in the shape of the next wraps. The printed "on the prediction" says how much of a sheet was seen.

## Files

* **Wrap numbers** (`number`, a NumPy `.npz`): one row per patch: `K` (cell and label), `wrap`, `confidence`, `main` (connected to
  the main piece), `centre` (z, y, x), `normal`, `size`; plus the axis, the winding direction and the path of the prediction. In Python,
  `Wraps.load(file).at(points)` gives the wrap number at any points and `.slice(z, y0, y1, x0, x1)` a labelled slice.
* **Maps** (`check -o`): per surface, `<name>.wrap.tif`, on the grid of the surface: 0 on its main wrap, ±n on another one, -9999 where no
  line is near; and the same as a picture.
* **Sheets**: tifxyz (`x.tif`, `y.tif`, `z.tif`, `meta.json`) at 10 voxels per step, written face towards the axis.
* **Spiral-fit inputs**: `winding_inference/` (type `winding_inference_crossings`), `relative_windings.json` (VC3D point collections),
  `umbilicus.json`. Winding direction +1 is `spiral_outward_sense: CW`, -1 is `ACW`.

## Tests

`pip install -e .[test] && pytest`. A made-up scroll with a known answer (deformed, with holes, glued sheets and loose layers) is solved in
both winding directions; the axis, the numbers, the sheets, the crossings and the verdicts of `check` are compared with the truth.

## Licence and credits

MIT. The results above use data that is not part of this repository: surface predictions, scans, annotations and traced surfaces from the
[Vesuvius Challenge open data](https://scrollprize.org/data) (CC BY-NC 4.0). The pictures in `docs/` show those data and carry the same licence.

Related work: the [spiral fit](https://arxiv.org/abs/2512.04927) by Paul Henderson and the Vesuvius Challenge team, whose input formats are used
here; and the reports of repeated and missing sheets in the published wraps of PHerc. 139, ScrollPrize/villa
[#1547](https://github.com/ScrollPrize/villa/issues/1547), [#3060](https://github.com/ScrollPrize/villa/issues/3060) and
[#3076](https://github.com/ScrollPrize/villa/issues/3076).

Several programs that number whole scrolls came out in the same days. This one was written independently of them; they are worth a look, and worth
asking for a second opinion: [sheetwalk](https://github.com/musicowololo-source/sheetwalk) (every winding of 21 scrolls as a flat surface with its
confidence), [turncount](https://github.com/YKZidan/turncount) (tests which of its numbers are sure and writes those for the spiral fit),
[scrollturns](https://github.com/NikhilGogu/scrollturns) (reads the scan itself), and [pherc139-unrolled](https://github.com/AndreasHad04/pherc139-unrolled)
and [voluta-paris4](https://github.com/AndreasHad04/voluta-paris4) (whole scrolls unrolled, from the team's winding network).
