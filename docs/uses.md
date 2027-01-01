# What else it is good for

<a name="flat-pieces"></a>
## Flat pieces

Six pieces that the team scanned in December 2026 (PHerc. 525, 608, 1482, 1585, 1592 and 1756) are no rolls but layers that lie flat on each other. No surface prediction has been published for them, and `unroll --flat` needs none:

```sh
axwraps unroll https://vesuvius-challenge-open-data.s3.amazonaws.com/PHerc1592p/volumes/20261223090132-8.139um-1.6m-99keV-masked-fast-q1-c64-v0.3.2.vcd3d.zarr/0 flat/ --flat --z 5888 6912
```

In these 1,024 slices of PHerc. 1592 it marks the sheets, counts 88 layers and writes each of them as a flat surface, 236 cm² in all, in 36 minutes. [PHYLLO](https://github.com/AndreasHad04/herculaneum-stacks) has taken all of these pieces apart, whole and by other means, and says how many faults it has.
Of the points of its 91 layers in these slices 86.7% lie, layer by layer, on a single one of ours (`check`; in the layer in the middle 94%; with the count of version 1.2 it was 87.5%); its author finds 89% between it and the surfaces of Forrest McDonald. Where two of them part, either can be wrong.

![A slice of PHerc. 1592 with every line in the colour of its layer, its 89 layers one after the other, and one of them enlarged](flat.jpg)

*Drawn with version 1.2.1, which counted 89 layers.*

<a name="check"></a>
## A check of any traced surface

On the 37 published hand-traced surfaces that cross slices 4608-5632 of PHerc. 139, 86% of the area is on one single wrap each. Most of the rest is in
seven neighbours, w040 to w046, which cross the gap to the next sheet and stay there: w041 and w042 end up showing the same papyrus, hole by hole.

![Papyrus on two published surfaces and on two of ours, with the slice through all four](sheets.jpg)

*Top: slice 4940, straightened along wrap 41 (heights exaggerated). Below: the scan on each surface. The bar under each strip is the wrap that the numbering gives: blue 42, orange 41.*

Two checks that do not use the numbers agree. w041 and w042 lie on top of each other in 76% of the area they share, w045 and w046 in 58%; among our sheets that is 1.3%. And where `check` says that a
surface has moved, the ink read on it is not the ink of our sheet of its own wrap (correlation 0.02 to 0.24) but that of the wrap where `check` puts it (0.93 to 0.95):

![The same letters on the wrap where check says that the surface is](ink.jpg)

<a name="spiral-fit"></a>
## The first input of a spiral fit

The fit wants a `winding_inference` store, which normally takes a neural network *and* an earlier fit of the same scroll. `export` writes it straight from the wrap numbers.
Fits of slices 8256-9152 of PHerc. Paris 4, from scratch, with the same settings, 10,000 steps and no human geometry at all, measured against the hand annotations:

| what tells the fit how the wraps are spaced | wraps between any two points | between neighbours | points on the same wrap | hand-traced patches: area on one wrap |
|---|---|---|---|---|
| `grad_mag`, the usual mode for a first fit | 44.0% | 92.8% | 96.0% | 35.8% |
| the published `winding_inference` of the team's network ⁶ | 49.9% | 93.4% | 95.6% | 49.5% |
| `axwraps export` (1.1.0) | 69.3% | 95.2% | 97.3% | 47.4% |
| `axwraps export` (1.2.0) | 65.8% | 94.7% | 96.2% | 48.3% |

Between the two versions these annotations cannot tell: 31 groups of points, with 90% ranges of 63.0 to 76.8% and 56.0 to 76.4% in the first column (published inference: 42.2 to 59.1%).

⁶ Not made from scratch: that network was trained on this scroll among others, and its rays start from an earlier fit with 4,610 hand-verified patches (its `manifest.json` says so).

<a name="join"></a>
## Together with another count

`join` puts what another program says about the same scroll into the same problem, with a fifth of the weight of our own relations. Tried with sheetwalk's count on ten scrolls, a thousand slices of each: 91.0% of the points of an ATLAS-15k patch are on the wrap of their patch (mean of the ten, where all have a number), 89.2% with our count
alone and 90.0% with sheetwalk's alone. The weight was chosen on PHerc. 1218 and 1545; of the other eight, six get better and two worse, by less than a point.
