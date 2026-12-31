# AxWraps

*Called `vesuvius-wraps` until version 1.1.0. The old address and the old command still work.*

**It unrolls a whole Herculaneum scroll from its scan, with one command, on a desktop PC.** Every line of papyrus gets the number of the wrap that it is on, all of them at once and with one count for the whole scroll; from those numbers it writes one flat surface per wrap.
Nobody traces or marks anything, and no spiral fit comes first. It starts from the surface prediction that the team has published for 36 scrolls, or from a better one that it makes itself, of any scan:

```sh
axwraps unroll PHerc0332 folder/
```

**Against the other programs,** at places that people traced, counted or followed by hand. As of 31 December 2026; [how each was measured, and by what margin](#how-right-is-it):

| | AxWraps | the others |
|---|---|---|
| **How close its sheets stay to the papyrus:** points of 313 fibres within 38 microns of the sheet of their turn, in a part of PHerc. Paris 4 where nothing was chosen | **85.2%** | scrollturns 67.4%, VOLUTA 64.1%, sheetwalk 62.3%, TurnLinks 59.7% |
| the same, for the 22 fibres that the team holds out in PHerc. 332 | **87.5%** | scrollturns 84.9%, Forrest 78.3% |
| **The team's own benchmark of PHerc. 332,** where it is ahead of all eleven spiral fits of the team in all four figures: points of the hand-drawn lines within a quarter of a winding | **79.4%** (80.7% ᵇ) | scrollturns 75.4% (80.6% ᵇ), Forrest 73.7% (74.2% ᵇ), the best of those fits 60.0% |
| **The count, along a sheet:** 1,040 pairs of traced patches of PHerc. 211, 800 and 1447 with the right number of turns between them | **94.6%** | TurnLinks 86.8%, sheetwalk 82.8% |
| **Sheets that it marks,** of every 100 that there are: in slices 1792-4608 of PHerc. 332, by the lines that people drew | **93** | the published prediction 81 |
| **Sheets that are not passed over,** at 60 random places each of PHerc. 211, 800, 1447 and Paris 4 ([the fibres of the papyrus show that they are there](#what-is-in-it-for-you)) | **100** | for every 100 of these TurnLinks has 73, 84, 86 and 87, and scrollturns 89 in Paris 4 |
| *Not first:* the count on the whole, from the published prediction alone: points of 1,378 traced patches of thirteen scrolls on the right wrap | 89.5% | TurnLinks 91.2% (twelve of the scrolls, with sheetwalk's count as a second opinion), sheetwalk 81.5% |
| *Not first:* held-out patches of PHerc. 332, grown on the published prediction: the area on one winding | 81.0% (86.3% if our sheets are moved onto its lines ᵃ) | TurnLinks 91.3%, sheetwalk 88.1% (both in the table of TurnLinks), Forrest 86.9% |
| *Not first:* surfaces traced on the published prediction of PHerc. Paris 4, points covered with the right number | 69.0% (76.1% ᵃ) | sheetwalk 75.1%, scrollturns 65.8%, VOLUTA 63.6% |

ᵃ Both of these were made on the lines of the published prediction, and with our sheets moved onto those lines, by up to 38 µm, we get the figure in brackets. But then they lie further from the fibres that people followed in the scan itself (85.2% becomes 81.3% in the first row), so they stay where they are.

ᵇ With the lines moved back onto the papyrus: Junlong Shen found that all 51 of them [lie 18 µm beside it](https://github.com/protonjls/villa/tree/pherc0332-slice-line-offset), to the same side. In their place AxWraps and scrollturns are level within a quarter of a winding, and within half of one it is 94.2% against 93.2%. All are asked by the surfaces that they have published. scrollturns also makes a volume with a winding number at every place, as the fits of the team have, and gives 83.1% for that one, on the lines as they are.

![PHerc. 332 unrolling, from its turn 62 to the core](docs/unrolling.webp)

*PHerc. 332, drawn from the sheets that the program wrote: 2.6 m of papyrus, from turn 62 to the core. Nothing was traced or marked by hand.*

* **It finds the sheets that the published predictions leave out** ([how that is known](#what-is-in-it-for-you)). A sheet that is not marked cannot be unrolled, and the count loses a turn there.
* **Its sheets stay on the papyrus,** closer than the published predictions do, and than the sheets of scrollturns, VOLUTA, sheetwalk and TurnLinks do at the same places: here are [four of them, picked at random](#close-up), a bad one among them.
* **It loses no turn** from winding 12 of PHerc. 332 to its edge (further in it takes a join of two sheets for a turn, as every program does that is given no marks).
* **It needs nothing prepared:** no umbilicus, no traced sheet, no spiral fit.

![All of PHerc. 332 unrolled from the numbers](docs/unrolled.jpg)

*All of PHerc. 332: 65 turns, 2,019 cm² (1,399 of them seen, the rest filled in between). Nothing was traced or marked by hand. The number above each stretch is its turn; the same cracks come back once a turn, a little changed every time. The thin white cuts are where one turn ends and the next begins: nothing is stretched to make them meet. Below, turns 30 and 29, enlarged: the fibres run on from one into the next.*

More scrolls, as they come out, the places where it went wrong as well: [docs/gallery.md](docs/gallery.md).

| command | what you get |
|---|---|
| `unroll` | *new:* everything, with one command. It runs `surface`, `number`, `sheets` and `picture` one after the other, prints each of them first, and goes on where it was stopped. Without a graphics card it does what can be done without one. With `--flat` it takes [a stack of flat layers](#flat-pieces) apart |
| `number` | the wrap number of every line, in one file. *New:* `--turns` asks a second network, so that no turn gets lost where the sheets are pressed together or where the prediction leaves some out (optional; needs a graphics card) |
| `surface` | *new:* the sheets of a scan, marked with a newer network than the one of the published predictions, which [leave many of them out](#what-is-in-it-for-you), and looked at twice where they are pressed together (optional; needs a graphics card) |
| `sheets` | one flattened tifxyz surface per wrap, ready for VC3D and for ink detection. *New:* it fills the gaps; and with `--turns` the second network shows it the way there (optional; needs a graphics card) |
| `picture` | *new:* the scroll unrolled, as above: its sheets side by side, read from the scan, with the number of every turn |
| `export` | inputs for the [spiral fit](https://github.com/ScrollPrize/villa/tree/main/spiral-fitting): a `winding_inference` store, relative windings, the umbilicus and the winding direction |
| `check` | the places where a traced surface (by hand, automatic, anybody's) moves to another sheet, and whether it is the surface or the numbering that is wrong |
| `join` | one count out of several: what other programs say about the same scroll goes into the same global problem |
| `draw` | slices like these |

![Twelve scrolls, one slice of each, every line in the colour of its wrap](docs/section.jpg)

*Colour goes from the inside to the outside. Below each scroll, how many wraps were found.*

## How it works

![Six steps in a piece of a slice of PHerc. 139: the scan, the patches, what they say about each other, one number for every patch, the sheets, the scroll unrolled](docs/how_it_works.jpg)

Every two patches that touch, or that face each other, or that the grain of the papyrus leads to from one another, say something about the difference of their numbers: 0, 1, or "one is missing here". Many of these relations are wrong: sheets that are glued, layers that
peel off, holes. Following a surface step by step, one wrong step is enough to end up on the neighbour, and everything after it is wrong as well. Here all of them are solved at once, over millions of patches, for the numbers that break the fewest, and a wrong one loses against the
many paths that go around it. How much each kind of relation is believed was learnt from short stretches of two scrolls where people have traced the sheets; for every other scroll it stays the same. Step by step: [docs/method.md](docs/method.md).

New in 1.2.0: `unroll`; `surface`; `number --turns`; `picture`; the axis of a scroll that has none published is found at all heights at once; contacts between two sheets are doubted by what is around them; the published map of the density of the sheets tells how many fit in a gap; the program walks
along the grain where the lines stop; `sheets` fills what is not seen, and `sheets --turns` asks the second network there. All of it, with the mistakes of 1.1.0 that are put right (one of them: it could not be installed with Python 3.10 or 3.11, though it said so): [docs/changes.md](docs/changes.md).

## How right is it?

![Nine places of PHerc. 139: the sheets, drawn over a scan four times as fine, which the program was not shown](docs/finer.jpg)

*To judge by eye.* Nine places of the first example below (PHerc. 139, slices 4864-5376, without a graphics card), picked at random among those where nine or more sheets pass. The lines are the
sheets, made from the scan of 9.4 µm; under them is the scan of 2.4 µm, which the program was not shown. Each piece is 2.1 x 1.3 mm. The sheets follow the papyrus along the side of the text; the
rings are the three places where one steps over to its neighbour, as it should not. In the fourth a sheet has come apart like a blister and closes again: it is still one line.

Every row asks for wrap numbers at places that people counted, traced or followed by hand. The program is not told any of it when it numbers a scroll, and all programs
are asked at the same points. The first column is what `unroll` does on a graphics card: it marks the sheets again (`surface`) and asks the second network (`--turns`). The others start from the published prediction.

| | 1.2.0 with `surface` and `--turns` | 1.2.0 with `--turns` | 1.2.0 | 1.1.0 | sheetwalk 1.1.0 |
|---|---|---|---|---|---|
| **PHerc. 332**, the 51 hand-drawn lines with which the team scores its spiral fits: points on their wrap ¹ | 91.7% | 84.6% ⁴ | 84.1% | 81.4% | 76.8% |
| **PHerc. Paris 4**, slices 13328-14448, *nothing was chosen on it*: any two points of a hand-counted group, 792 pairs ² | 100.0% | | 100.0% | 99.7% | 99.0% |
| **PHerc. Paris 4**, slices 16896-17408, *nor on this*: the same, 980 pairs | 92.0% | | 92.2% | 41.5% | 95.9% |
| **Thirteen scrolls**, a thousand slices of each: points of 1,378 ATLAS-15k patches on the wrap of their patch ³ | | 89.5% | 88.0% | 84.9% | 81.5% |
| ... only the points that all of them give a number to ³ | | 93.3% | 92.0% | 88.8% | 91.3% |
| **Twelve of them**, far along one sheet: 4,599 pairs of ATLAS-30K patches with the right number of turns between them ³ | | 83.2% | 75.6% | 72.6% | 78.6% |
| **PHerc. 211, 800 and 1447**, the same, but only between patches that the network of `surface` has not learnt from: 1,040 pairs ³ | **94.6%** | 87.7% | 80.5% | 74.9% | 82.8% |
| **PHerc. 139, 332 and 1451**, fibres followed by hand: points on the wrap of their fibre, mean of the three | | | 68.9% | 66.1% | 66.5% |

¹ The team's best fit has 88.0%, and [scrollturns](https://github.com/NikhilGogu/scrollturns) has 94.0%: for this scroll it is the best count there is. The second look of `surface` was chosen
on these lines, so ours is not a blind result. ² An easy part of the scroll: the difference to sheetwalk is within the noise. ³ The network of `surface` learnt from ATLAS-15k, so the first column is not judged by those patches, nor by pairs of ATLAS-30K that lie within half a millimetre of them. That `--turns` asks where the sheets have room was tried first on
PHerc. 139 and 800; of the others nothing was looked at with it before, and there it is ahead as well (85.6% of all points and 91.6% of the pairs right, sheetwalk 79.0% and 87.2%). PHerc. 139 is counted on its common scan here. On the finer one, which the program takes by itself, all of its pairs come out right (sheetwalk, which took that one: 98.3%). 97% of the points have a number here, 90% in sheetwalk. ⁴ Where the sheets are pressed together `--turns` is little help without `surface`: the published prediction leaves out many of them there, and without enlarging the scan the network misses them, too. `unroll` marks the sheets again first.

[TurnLinks](https://github.com/marttibot/turnlinks) published its windings of twelve of the thirteen scrolls on 29 and 30 December, solved from the same predictions with sheetwalk's count as a second opinion. At the same points of those twelve it has 91.2% of the points of the patches right and AxWraps 89.5% (1.7 points less, 1.1 to 2.4); on the pairs the two are level.
Against what `unroll` does, which marks the sheets of the scan again, it is behind: 86.8% of the 1,040 pairs of PHerc. 211, 800 and 1447, AxWraps 94.6% ([measurements](docs/measurements.md#turnlinks-on-the-same-scrolls)).

The unrolled sheets, by the rule that scrollturns published: how many points of the lines that people drew are less than 38 microns from the sheet of their own turn. *Forrest* are the two unwraps of the whole scroll that Forrest McDonald has published.

| | `sheets --turns` | `sheets` | scrollturns | VOLUTA | sheetwalk | Forrest, 24 Dec. | Forrest, 29 Dec. |
|---|---|---|---|---|---|---|---|
| **PHerc. Paris 4**, slices 13360-14416, *nothing was chosen on it*: 313 evaluation fibres of the team | 85.2% | 84.3% | 67.4% | 64.1% | 62.3% | | |
| **PHerc. 332**, all of it: the 51 lines of the team | 92.7% | 91.7% | 88.8% | 85.2% | 68.5% | 80.9% | 85.0% |
| the same: 172 fibres, followed by hand from the core to the edge | 85.2% | 83.4% | 82.9% | | | 73.5% | 66.7% |
| the same: the 22 fibres that the team holds out ³ᵃ | 87.5% | 86.0% | 84.9% | | | 78.3% | 66.6% |

³ᵃ Nothing was chosen on them. They were read three times, the last one for the table below, always with everything else finished; the first time, before `sheets` had its last two steps, 84.1% was held.

<a name="close-up"></a>**Close up.** At 260 places in that part of PHerc. Paris 4 a fibre that a person followed in the scan can be cut lengthwise. Along the fibre, the middle of what the published prediction marks stays at the same depth of the papyrus, within 19 microns, at 64% of the points,
and the sheets of AxWraps at 89%: better at 236 of the places, worse at 15. The surfaces of the other programs stay there at 73% (scrollturns), 66% (VOLUTA), 61% (sheetwalk) and 61% (TurnLinks) of the points. (`bench/closeup.py`. The lines that `surface` marks stay there at 95%; the sheets are a little smoother than they are.) The first four of those places in a random order:

![Four places in the 2.4 micron scan of PHerc. Paris 4, with the lines of the published prediction to the left and the sheets of AxWraps to the right](docs/closeup.jpg)

*Green: the fibre. 1.15 mm from side to side. In the third, where the papyrus is crushed, both go wrong: the lines of the prediction break off, and our sheets cross each other, because the count calls the same sheet 5 on the left and 4 on the right.
The loose strips that neither of them marks, at the top of the second place and in the middle of the fourth, are not turns. A sheet of papyrus is two layers, one with its fibres lying and one with them upright; in these strips they are all upright: they are backs of sheets that have come off.*

The four figures by which the team judges its spiral fits of PHerc. 332 ([its page](https://dl.ash2txt.org/datasets/spiral_datasets/PHerc0332/20251211183505/README.md)). They were made to ask a fit, which has a winding everywhere. `bench/team332.py` asks surfaces, in the way that [TurnLinks](https://github.com/marttibot/turnlinks) worked out; where there is no surface, the point counts as wrong.

| PHerc. 332, all of it | 51 hand-drawn lines: points within 1/4 winding | within 1/2 | 597 held-out patches: area on one winding | 22 held-out fibres: points on a wrong winding |
|---|---|---|---|---|
| **`unroll`** | **79.4%** | **93.7%** | 81.0% | **14.3%** |
| scrollturns | 75.4% | 91.6% | 81.6% | 15.0% |
| Forrest, 24 Dec. | 71.5% | 87.0% | 79.2% | 49.5% |
| Forrest, 29 Dec. | 73.7% | 91.7% | **86.9%** | 79.8% |
| the best of the team's eleven fits, figure by figure | 60.0% | 88.0% | 75.9% | 17.2% |

On the lines ours are ahead of the others in the table by more than the margin; on the fibres they are level with scrollturns. But the lines themselves lie 18 µm beside the papyrus, all of them to the same side, as Junlong Shen [found](https://github.com/protonjls/villa/tree/pherc0332-slice-line-offset). With every one of them moved back AxWraps has 80.7% and 94.2% on them, scrollturns 80.6% and 93.2%, Forrest's unwraps 76.1% and 88.1%, 74.2% and 91.6%: level with scrollturns within a quarter of a winding, and a point ahead within half of one. (The table asks everybody's surfaces. scrollturns also makes a volume with a winding number at every place, as the fits have, and gives 83.1 and 94.4% on the lines for that one.) The patches were grown by a program on the published prediction, and the unrolls that start from it do best on them (sheetwalk: 88.1%, in the table of TurnLinks). 94% of their points lie within 19 µm of one of its lines, 52% as near to a line of ours. When our sheets are moved onto its lines, by up to 38 µm, the patches give 86.3%, and everything else gets worse: 70.6% and 91.4% on the lines, 19.1% on the fibres (more is worse).
TurnLinks itself moves the surfaces of another program onto fibres that people traced: with 244 of them and the surfaces of scrollturns it has 75.5, 93.1, 82.4 and 11.5%. The network that `--turns` asks has most likely learnt from fibres of this scroll, as for scrollturns and Forrest ⁵; the fits of the team do not ask it.

By the rule with which SpiraFolia, DETOUR and sheetwalk compare themselves, on surfaces that people traced on the published prediction (slices 13456-14320 of PHerc. Paris 4, where nothing was chosen), ours cover 73.9% of the points, sheetwalk's 79.5%, those of scrollturns 70.2% and of VOLUTA 67.3%; of what they cover, 93 to 95% has the right number in all four.
Moved onto the lines of that prediction ours cover 81.0%, more than any of them, but then they hold fewer of the fibres that people followed in the scan itself. Why they stay where they are: [docs/measurements.md](docs/measurements.md).

**Three blind tests, the first one bad.** Slices 15104-16128 of PHerc. Paris 4 were opened once, with a version that was then thought to be final: 75.2% of the pairs right, sheetwalk 92.5%,
1.1.0 56.0%. One ring near the centre was a number too high, where a sheet has come apart in two layers. What went wrong there led to the present version, which gets 93.5% on those slices. As that is
no longer blind, two other parts of the scroll were kept for the end: the second and the third row of the table. In the third, sheetwalk is ahead on the pairs that it numbers, and leaves 17% of
the points without a number. Starting from the sheets of `surface`, four of the 90 points come out wrong, one after the other in the longest group, where the sheets are pressed together: that makes
15% of the pairs. With `--turns` it is two of them, and 8% of the pairs. Starting from the published prediction, eight points are wrong, seven of them in a shorter group.

Where every number comes from, its margin, and which parts of which scrolls were used to develop the program: [docs/measurements.md](docs/measurements.md). The scripts are in [`bench/`](bench); they take
any wrap file and say where the annotations come from.

## Quick start

```sh
pip install git+https://github.com/axquiles/AxWraps        # Python 3.12 or newer, tested on Linux and Windows
# on Windows, for the graphics card, first PyTorch with CUDA (https://pytorch.org/get-started/locally; pip brings the one without) and `pip install triton-windows`

# to see it work: 512 slices of PHerc. 139, 12 minutes without a graphics card (--volume: the scan on which people have traced it; there is a finer one, too)
axwraps unroll PHerc0139 first/ --volume 20250728140407 --z 4864 5376 --quick

# a whole crushed scroll: five to six hours with a GeForce RTX 5070 Ti; it needs 25 GB of memory
axwraps unroll PHerc0332 pherc332/

# any other scan, by the path or the URL of one level of it, best at 8 to 10 microns: here PHerc. 1667 (graphics card)
S=https://vesuvius-challenge-open-data.s3.amazonaws.com/PHerc1667/volumes/20251217075048-2.399um-0.2m-78keV-masked-fast-q1-c64-v0.3.2.vcd3d.zarr
axwraps unroll $S/2 pherc1667/ --z 5040 5264
```

It leaves the picture (`unrolled.jpg`), the surfaces (`sheets/`) and the numbers (`wraps.npz`). Every command that it runs also works alone, and has more options:

```sh
# number a region: here 1024 slices of PHerc. 139
axwraps number --scroll PHerc0139 --volume 20250728140407 --z 4608 5632 -o wraps.npz

# or mark its sheets with the newer network first (graphics card)
axwraps surface --scroll PHerc0139 --volume 20250728140407 --z 4608 5632 -o surface.zarr
axwraps number --surface surface.zarr --z 4608 5632 -o wraps.npz

# a crushed scroll: ask the team's winding model as well, where the sheets are pressed together (graphics card)
axwraps number --surface surface.zarr --turns turns.npz -o wraps.npz

axwraps sheets wraps.npz sheets/ --wraps -21 -20 -19 -18          # one surface per wrap
axwraps sheets wraps.npz sheets/ --turns gaps/                    # all of them, and the winding model is asked in the gaps too (graphics card)
axwraps picture sheets/ unrolled.jpg                              # all of them side by side
axwraps check wraps.npz path/to/surfaces -o maps/                 # any tifxyz folder, or a folder full of them
axwraps export wraps.npz spiral-inputs/                           # inputs of the spiral fit
axwraps join wraps.npz path/to/sheetwalk/PHerc1218 -o joined.npz  # together with another count of the same scroll, on the same scan
axwraps draw wraps.npz 5120 slice.png --side-by-side --level 2 --scale 0.25 --scan https://vesuvius-challenge-open-data.s3.amazonaws.com/PHerc0139/volumes/20250728140407-9.362um-1.2m-113keV-masked-fast-q1-c64-v0.3.2.vcd3d.zarr
```

* Step by step, with what every command prints and what to look at: [docs/walkthrough.md](docs/walkthrough.md).
* `--scroll` works today with the 36 scrolls of the open data bucket that have a published surface prediction, and streams only what it needs. When a scroll was predicted on several scans, it takes the finest one that shows the whole of it, and says so; `--volume` takes another. Without `--z` the whole scroll is numbered.
* `--surface PATH_OR_URL` takes any other binary surface prediction (zarr v2, or v3 with `vc-delta3d`). `unroll --flat` (and `number --flat`) is for [pieces that are a stack of layers](#flat-pieces) and never go round.
* The axis is the published umbilicus when there is one; otherwise it is found in the surface prediction. `--axis FILE --no-directions` works without a connection.
* `--turns` keeps what the second network says (`number` in a file, `sheets` in a folder), so that it is asked only once. It downloads 1.2 GB the first time (`surface` 2.7, of which it keeps 0.13) and needs a graphics card with 8 GB, as `surface` does. (With their memory held to 5.3 GB both of them ran, too, at a third of the speed.) For all of PHerc. 332, on a GeForce RTX 5070 Ti and with the scan on disk, that is about an hour and a quarter in each of them; `number --turns` on a
  thousand slices of a scroll with more room between its sheets, from the published prediction, three to ten minutes.
* On a graphics card the networks are compiled once they have seen 200 cubes. That takes a minute or two, and then they are twice as fast. It needs a C compiler and the headers of Python (on Ubuntu, `sudo apt install gcc python3-dev`), on Windows only `pip install triton-windows`; without them the program says so and goes on. `TORCH_COMPILE_DISABLE=1` turns it off.
* What it streams stays in `~/.cache/axwraps`, so nothing is downloaded twice. `AXWRAPS_CACHE` puts it elsewhere, and the folder can be deleted at any time.
* The numbers are relative: the origin is arbitrary. `sheets --offset` shifts the names to match an existing numbering.
* The winding direction is measured, and the program says when it is not clear. Tried on 36 scrolls and pieces of scrolls: clear in 21. The open data catalogue has the direction of 16 of those, and 13 agree; the other three are PHerc. 343P, 483A and 500P2.

It is not the fastest. An Intel i9-10900 with 64 GB of memory numbers 1,024 slices of PHerc. 139 in 22 minutes without a graphics card, once they are downloaded. From the scan to the picture, with a GeForce RTX 5070 Ti and both networks, 256 slices of it take 31 minutes, and all of PHerc. 332
five to six hours. scrollturns gives two hours for that scroll, and sheetwalk two for all of PHerc. Paris 4 on four cores.

## What is in it for you

**The sheets that the published predictions leave out.** A sheet without a line gets no number, and no program can unroll it. In forty places picked at random in each of four scrolls the published surface predictions mark 62 of every 100 sheets in PHerc. 211, 70 in 800, 72 in 1447 and 74 in 332, and `surface` marks 87, 90, 88 and 87. How many there are is taken from the count that the program makes from the scan. Where the lines that people drew tell it, in slices 1792-4608 of PHerc. 332, the published prediction marks 81 and `surface` 93. What `surface` writes is a zarr like the published ones, so whatever starts from those can start from it. In a thousand slices of PHerc. 800 `unroll` gets 1,300 cm² of sheets over 137 turns that way, 828 of them seen; from the published prediction it is 1,097 cm² over 125 turns, 697 seen.

**And the turns that go with them.** Where a sheet has no line over a long way a turn is missing from the count, and a program that starts from the published prediction cannot know it. On the same straight ways from the core to the edge of PHerc. 211, 800 and 1447 there are, for every 100 turns that AxWraps counts from the scan, 76, 88 and 92 in TurnLinks, 82, 92 and 94 in sheetwalk, and 76, 86 and 89 in AxWraps itself when it starts from that prediction.

Nobody has marked the turns there, but the papyrus can be asked. A sheet is two layers of strips, one with its fibres along the wrap and one with them upright, so on the way through a stack of sheets the fibres lie along the wrap once for every sheet. We laid the stack flat at 60 places picked at random in each scroll, and counted those layers. Where the marks of people confirm the count there is about one for every sheet; a program that passes over sheets has more:

![Five sheets of PHerc. 800, one after the other, each with its own fibres; and below, for five scrolls and every program, how many such layers there are for every sheet that it has](docs/layers.jpg)

*Above: a stack that I counted by eye before I knew what any program says about it: the same five sheets. Below: `bench/layers.py` asks this of the sheets of any program, in any scroll, and needs no marks ([how, and by what margin](docs/measurements.md#how-many-turns-there-are)).*

![Four scrolls, one place of each: the scan, the lines of the published prediction, and those of surface](docs/marked.jpg)

*One line is one sheet, except where a sheet has come apart into its two layers. Of every scroll the place in the middle of its ten, not the best one.* How the marked sheets were counted, and why not by the team's map of their density, which shows too many where they are pressed together: [docs/measurements.md](docs/measurements.md#how-many-of-the-sheets-are-marked).

<a name="flat-pieces"></a>**Flat pieces.** Six pieces that the team scanned in December 2026 (PHerc. 525, 608, 1482, 1585, 1592 and 1756) are no rolls but layers that lie flat on each other. No surface prediction has been published for them, and `unroll --flat` needs none:

```sh
axwraps unroll https://vesuvius-challenge-open-data.s3.amazonaws.com/PHerc1592p/volumes/20261223090132-8.139um-1.6m-99keV-masked-fast-q1-c64-v0.3.2.vcd3d.zarr/0 flat/ --flat --z 5888 6912
```

In these 1,024 slices of PHerc. 1592 it marks the sheets, counts 89 layers and writes each of them as a flat surface, 246 cm² in all, in 36 minutes. [PHYLLO](https://github.com/AndreasHad04/herculaneum-stacks) has taken all of these pieces apart, whole and by other means, and says how many faults it has.
Of the points of its 91 layers in these slices 87.5% lie, layer by layer, on a single one of ours (`check`; in the layer in the middle 94%); its author finds 89% between it and the surfaces of Forrest McDonald. Where two of them part, either can be wrong.

![A slice of PHerc. 1592 with every line in the colour of its layer, its 89 layers one after the other, and one of them enlarged](docs/flat.jpg)

**A whole scroll, without losing a turn.** Where sheets are pressed together, whatever follows them loses a turn sooner or later, and every number further out is one off. A line that goes around the scroll a few times does not notice. The team's hand-made
anchors do: 194 fibres of PHerc. 332, tied to absolute turns. `number --turns` and [scrollturns](https://github.com/NikhilGogu/scrollturns) keep the count from winding 12 up to the edge. ⁵

![PHerc. 332: turns lost from the core to the edge by six programs, against the anchors of the team](docs/turns.png)

*The last column is only 39 anchors, on two fibres at the very edge; with `--turns` half of them are on their turn.*

![One slice of PHerc. 332 through the sheets of every program, with the anchors of the team on top](docs/slice.jpg)

And one of the places where a turn gets lost, in that same slice. A and B are two anchors half a millimetre apart on one fibre, so they lie on one sheet: the sheet through A has to go through B.

![The sheet through A in four programs: in two of them it also goes through B](docs/jump.jpg)

⁵ The settings of `--turns` were chosen on this scroll, looking at these fibres, on slices 1792-4608 and, for the core, on all of it; 22 that the team holds out were left aside and read only at the end (last column). The network has most likely learnt from fibres of this scroll:
the settings in its checkpoint name a set `s3_sd2_traced`, and Scroll 3 is PHerc. 332. That goes for the other programs that ask it too, scrollturns and Forrest's. Forrest McDonald's unwraps are published with the ink read on them, and for reading a lost turn matters little; for the order of the text, and for a fit, it does. What the anchors on a wrong turn are, where no turn is lost, is in [docs/measurements.md](docs/measurements.md).

**A check of any traced surface.** On the 37 published hand-traced surfaces that cross slices 4608-5632 of PHerc. 139, 86% of the area is on one single wrap each. Most of the rest is in
seven neighbours, w040 to w046, which cross the gap to the next sheet and stay there: w041 and w042 end up showing the same papyrus, hole by hole.

![Papyrus on two published surfaces and on two of ours, with the slice through all four](docs/sheets.jpg)

*Top: slice 4940, straightened along wrap 41 (heights exaggerated). Below: the scan on each surface. The bar under each strip is the wrap that the numbering gives: blue 42, orange 41.*

Two checks that do not use the numbers agree. w041 and w042 lie on top of each other in 76% of the area they share, w045 and w046 in 58%; among our sheets that is 1.3%. And where `check` says that a
surface has moved, the ink read on it is not the ink of our sheet of its own wrap (correlation 0.02 to 0.24) but that of the wrap where `check` puts it (0.93 to 0.95):

![The same letters on the wrap where check says that the surface is](docs/ink.jpg)

**The first input of a spiral fit.** The fit wants a `winding_inference` store, which normally takes a neural network *and* an earlier fit of the same scroll. `export` writes it straight from the wrap numbers.
Fits of slices 8256-9152 of PHerc. Paris 4, from scratch, with the same settings, 10,000 steps and no human geometry at all, measured against the hand annotations:

| what tells the fit how the wraps are spaced | wraps between any two points | between neighbours | points on the same wrap | hand-traced patches: area on one wrap |
|---|---|---|---|---|
| `grad_mag`, the usual mode for a first fit | 44.0% | 92.8% | 96.0% | 35.8% |
| the published `winding_inference` of the team's network ⁶ | 49.9% | 93.4% | 95.6% | 49.5% |
| `axwraps export` (1.1.0) | 69.3% | 95.2% | 97.3% | 47.4% |
| `axwraps export` (1.2.0) | 65.8% | 94.7% | 96.2% | 48.3% |

Between the two versions these annotations cannot tell: 31 groups of points, with 90% ranges of 63.0 to 76.8% and 56.0 to 76.4% in the first column (published inference: 42.2 to 59.1%).

⁶ Not made from scratch: that network was trained on this scroll among others, and its rays start from an earlier fit with 4,610 hand-verified patches (its `manifest.json` says so).

**Together with another count.** `join` puts what another program says about the same scroll into the same problem, with a fifth of the weight of our own relations. Tried with sheetwalk's count on ten scrolls, a thousand slices of each: 91.0% of the points of an ATLAS-15k patch are on the wrap of their patch (mean of the ten, where all have a number), 89.2% with our count
alone and 90.0% with sheetwalk's alone. The weight was chosen on PHerc. 1218 and 1545; of the other eight, six get better and two worse, by less than a point.

## Limits

* **It sees what the prediction sees.** Where two sheets are glued for a long way, or many lines are missing, the number can be one off on one side. `confidence` marks the doubtful patches. Without a graphics card it starts from the published prediction, and the sheets that this one leaves out are missing from the result.
* **It goes wrong at one place, and carries on.** Where sheets are pressed together over some centimetres, one of them can slip to its neighbour, and every number behind that place is one off (`--turns` is there for that). So two far points of one sheet are the hardest question: more than two
  centimetres apart, 56.6% of the pairs come out right with `--turns`, 37.8% without it, and 55.1% in sheetwalk.
* **Size of the region.** A sheet that is glued to its neighbour here is often free a few millimetres above. Give it 1,024 slices or more, 3,000 if the scroll is crushed. The first and last hundred slices rest on fewer relations.
* **Winding direction in crushed scrolls.** Few sheets can be followed all the way round, so it may stay unclear. `--sense` gives it by hand.
* **`check` compares, it does not decide alone.** With a small region or a poor prediction the numbering can be the one that is wrong. That is what the verdict of every zone is for: *the surface moved*, *doubt the numbering*, or *unclear*.

## Files

* **What `unroll` leaves** in its folder: `unrolled.jpg`, `sheets/` and `wraps.npz`; and `surface.zarr`, `turns.npz` and `gaps/`, which are what the networks have said. Keep those as long as you may want to go on or to do a step again.
* **Wrap numbers** (`number`, a NumPy `.npz`): one row per patch: `K` (cell and label), `wrap`, `confidence`, `main` (connected to the main piece), `centre` (z, y, x), `normal`, `size`; plus the axis, the winding direction and the path of the
  prediction. In Python, `Wraps.load(file).at(points)` gives the wrap number at any points and `.slice(z, y0, y1, x0, x1)` a labelled slice.
* **Surface prediction** (`surface`, zarr v2): 255 on a sheet, 0 elsewhere, on the grid of the scan; `.zattrs` says which scan and which network.
* **Maps** (`check -o`): per surface, `<name>.wrap.tif`, on the grid of the surface: 0 on its main wrap, ±n on another one, -9999 where no line is near; and the same as a picture.
* **Sheets**: tifxyz (`x.tif`, `y.tif`, `z.tif`, `meta.json`) with a point every 5 voxels (`--step`), written face towards the axis, and `turn.tif` with the winding coordinate of every point: the wrap plus the part of the turn that has been made, so that it goes on
  evenly from one wrap to the next. The surfaces of other programs carry the same file, and `bench/held.py` measures them all alike. The coordinates are voxels of the surface prediction. For the scans at 2.4 µm that one is made on their level 2: `--mesh-scale 4` writes the
  sheets on the full scan.
* **In VC3D**: the object store of the team takes the sheets, the relative windings and the umbilicus (*Import from Folder*, or `vc_object_ingest`) without a problem reported, and `vc_render_tifxyz` draws the sheets as they are.
* **Spiral-fit inputs**: `winding_inference/` (type `winding_inference_crossings`), `relative_windings.json` (VC3D point collections), `umbilicus.json`. Winding direction +1 is `spiral_outward_sense: CW`, -1 is `ACW`.

`pip install -e .[test] && pytest` solves made-up scrolls with a known answer (deformed, crushed, with holes, glued sheets and loose layers, wound both ways) and compares everything with the truth.

## Licence and credits

MIT. All the code in this repository was written for it. What comes from others, and why it is here:

* **Data.** Surface predictions and normals, scans, annotations and traced surfaces from the [Vesuvius Challenge open data](https://scrollprize.org/data) (CC BY-NC 4.0), to run the program and to measure it: among them the hand-counted wraps
  of PHerc. Paris 4, the hand-drawn lines and fibres of PHerc. 139, 332 and 1451, and the sheets of PHerc. 1447 traced by Youssef Nader. The ATLAS-15k patches of Samir Lerognon (MIT) are used to measure, too. The pictures in `docs/` show those data and carry the same licence.
* **Networks.** `surface` runs [`atlas-mini-h-3d-ink-prize`](https://huggingface.co/Qualzz20/atlas-mini-h-3d-ink-prize) by Samir Lerognon (MIT), which starts from the team's [DINOVOL](https://huggingface.co/scrollprize/g256_compassrope_qknorm_step_781000).
  `number --turns` and `sheets --turns` run the team's [winding surface model v3](https://huggingface.co/scrollprize/winding_surface_model_v3). None of them is part of this repository: the program downloads the weights from Hugging Face (the pages of the team's two networks state no licence)
  and puts them in code of its own.
* **Ideas.** Two in 1.2.0 come from reading [scrollturns](https://github.com/NikhilGogu/scrollturns) by Nikhil Gogu: that the sheets of PHerc. 332 come apart when the scan is enlarged, and that two pieces should be joined only where many points agree.
  scrollturns and Forrest McDonald's unwraps of 23 and 24 December ask the winding surface model with the scan enlarged one and a half times; that is why it was tried here again, after it had failed without enlarging.
* **Another count, if you want it.** `join` reads what other programs have published for the same scroll ([sheetwalk](https://github.com/musicowololo-source/sheetwalk), scrollturns, [turncount](https://github.com/YKZidan/turncount)) and adds it to a count of this program. Nothing of theirs is used otherwise; in the tables they are there to compare with.

Related work: the [spiral fit](https://arxiv.org/abs/2512.04927) by Paul Henderson and the Vesuvius Challenge team, whose input formats are used here; the team's [fibre winding pipeline](https://github.com/ScrollPrize/villa/pull/3097), which gives a winding to every traced fibre of PHerc. Paris 4; and the reports of repeated and missing sheets in the published wraps of PHerc. 139,
ScrollPrize/villa [#1547](https://github.com/ScrollPrize/villa/issues/1547), [#3060](https://github.com/ScrollPrize/villa/issues/3060) and [#3076](https://github.com/ScrollPrize/villa/issues/3076). Several programs that number whole scrolls came
out in the same weeks, independently of each other. They are worth a look, and worth asking for a second opinion: [sheetwalk](https://github.com/musicowololo-source/sheetwalk) (every winding of more than twenty scrolls as a flat surface with
its confidence), [scrollturns](https://github.com/NikhilGogu/scrollturns), [lattice-unroll](https://github.com/mrwatts88/lattice-unroll), [winding-field](https://github.com/LimeGS/winding-field), [turncount](https://github.com/YKZidan/turncount),
[SpiraFolia](https://github.com/saksham-loonker/SpiraFolia), [DETOUR](https://github.com/let-the-dreamers-rise/detour) (it also finds where a closed roll was glued together, and puts what is read on it in pages), [jury](https://github.com/RaduGoga/jury), [pherc139-unrolled](https://github.com/AndreasHad04/pherc139-unrolled) and [voluta-paris4](https://github.com/AndreasHad04/voluta-paris4). [tight-sheets](https://github.com/Caf3z1n/tight-sheets) marks sheets that the published prediction misses, too, with a small network that does without a graphics card.

Who did what: Claude (Claude Code) wrote the code, the measurements and this text. I direct the work and decide what gets published. Two of the ideas behind this version are mine: that a count has to come out the same in whatever direction you cross the scroll, which is how the missing sheets came to light, and that the fibres can tell one sheet from the next, which is how we know that they are there.
