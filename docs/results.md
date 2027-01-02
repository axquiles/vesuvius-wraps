# How right is it?

Next to the other programs, at the same places for all of them. Where every number comes from, its margin, and how to repeat it: [docs/measurements.md](measurements.md).

![Nine places of PHerc. 139: the sheets, drawn over a scan four times as fine, which the program was not shown](finer.jpg)

*To judge by eye.* Nine places of the first example below (PHerc. 139, slices 4864-5376, without a graphics card), picked at random among those where nine or more sheets pass. The lines are the
sheets, made from the scan of 9.4 µm; under them is the scan of 2.4 µm, which the program was not shown. Each piece is 2.1 x 1.3 mm. The sheets follow the papyrus along the side of the text; the
rings are the three places where one steps over to its neighbour, as it should not. In the fourth a sheet has come apart like a blister and closes again: it is still one line.

## The numbers

Every row asks for wrap numbers at places that people counted, traced or followed by hand. The program is not told any of it when it numbers a scroll, and all programs
are asked at the same points. The first column is what `unroll` does on a graphics card: it marks the sheets again (`surface`) and asks the second network (`--turns`). The others start from the published prediction.

| | 1.2.0 with `surface` and `--turns` ⁰ | 1.2.0 with `--turns` | 1.2.0 | 1.1.0 | sheetwalk 1.1.0 |
|---|---|---|---|---|---|
| **PHerc. 332**, the 51 hand-drawn lines with which the team scores its spiral fits: points on their wrap ¹ | 91.7% | 84.6% ⁴ | 84.1% | 81.4% | 76.8% |
| **PHerc. Paris 4**, slices 13328-14448, *nothing was chosen on it*: any two points of a hand-counted group, 792 pairs ² | 100.0% | | 100.0% | 99.7% | 99.0% |
| **PHerc. Paris 4**, slices 16896-17408, *nor on this*: the same, 980 pairs | 92.0% | | 92.2% | 41.5% | 95.9% |
| **Thirteen scrolls**, a thousand slices of each: points of 1,378 ATLAS-15k patches on the wrap of their patch ³ | | 89.5% | 88.0% | 84.9% | 81.5% |
| ... only the points that all of them give a number to ³ | | 93.3% | 92.0% | 88.8% | 91.3% |
| **Twelve of them**, far along one sheet: 4,599 pairs of ATLAS-30K patches with the right number of turns between them ³ | | 83.2% | 75.6% | 72.6% | 78.6% |
| **PHerc. 211, 800 and 1447**, the same, but only between patches that the network of `surface` has not learnt from: 1,040 pairs ³ | **94.6%** | 87.7% | 80.5% | 74.9% | 82.8% |
| **PHerc. 139, 332 and 1451**, fibres followed by hand: points on the wrap of their fibre, mean of the three | | | 68.9% | 66.1% | 66.5% |

⁰ 1.2.1 counts as 1.2.0 does; what it changes is the sheets. 1.3.0 counts better along a sheet when it starts from the scan: 96.1% of the 1,040 pairs of PHerc. 211, 800 and 1447. In PHerc. 332 and in the first part of PHerc. Paris 4 it is level, 91.5% and 100.0% ([measurements](measurements.md#the-same-relations-solved-to-the-end)); the other rows were not asked again, and from a published prediction it counts as 1.2 does. 1.4.0 counts the same, unless it is asked for the joints of the core ([below](#a-whole-scroll-without-losing-a-turn)). ¹ The team's best fit has 88.0%, and [scrollturns](https://github.com/NikhilGogu/scrollturns) has 94.0%: for this scroll it is the best count there is. The second look of `surface` was chosen
on these lines, so ours is not a blind result. ² An easy part of the scroll: the difference to sheetwalk is within the noise. And 96 of every 100 of these pairs lie within 11 mm of the axis. Further out people have counted only 11 turns, in five short groups, and there ours has turns too many ([below](#correction)). ³ The network of `surface` learnt from ATLAS-15k, so the first column is not judged by those patches, nor by pairs of ATLAS-30K that lie within half a millimetre of them. That `--turns` asks where the sheets have room was tried first on
PHerc. 139 and 800; of the others nothing was looked at with it before, and there it is ahead as well (85.6% of all points and 91.6% of the pairs right, sheetwalk 79.0% and 87.2%). PHerc. 139 is counted on its common scan here. On the finer one, which the program takes by itself, all of its pairs come out right (sheetwalk, which took that one: 98.3%). 97% of the points have a number here, 90% in sheetwalk. ⁴ Where the sheets are pressed together `--turns` is little help without `surface`: the published prediction leaves out many of them there, and without enlarging the scan the network misses them, too. `unroll` marks the sheets again first.

[TurnLinks](https://github.com/marttibot/turnlinks) published its windings of twelve of the thirteen scrolls on 29 and 30 December, solved from the same predictions with sheetwalk's count as a second opinion. At the same points of those twelve it has 91.2% of the points of the patches right and AxWraps 89.5% (1.7 points less, 1.1 to 2.4); on the pairs the two are level.
Against what `unroll` does, which marks the sheets of the scan again, it is behind: 86.8% of the 1,040 pairs of PHerc. 211, 800 and 1447, AxWraps 96.1% ([measurements](measurements.md#turnlinks-on-the-same-scrolls)).

## The sheets

By the rule that scrollturns published: how many points of the lines that people drew are less than 38 microns from the sheet of their own turn. *Forrest* are the two unwraps of the whole scroll that Forrest McDonald has published. Ours are those of 1.2.1; with 1.3.0 the first column is 85.1, 92.8 and 83.7% in the first three rows.

| | `sheets --turns` | `sheets` | scrollturns | VOLUTA | sheetwalk | Forrest, 24 Dec. | Forrest, 29 Dec. |
|---|---|---|---|---|---|---|---|
| **PHerc. Paris 4**, slices 13360-14416, *nothing was chosen on it*: 313 evaluation fibres of the team | 85.0% | 84.3% | 67.4% | 64.1% | 62.3% | | |
| **PHerc. 332**, all of it: the 51 lines of the team | 92.7% | 91.7% | 88.8% | 85.2% | 68.5% | 80.9% | 85.0% |
| the same: 172 fibres, followed by hand from the core to the edge | 83.8% | 83.4% | 82.9% | | | 73.5% | 66.7% |
| the same: the 22 fibres that the team holds out ³ᵃ | 87.0% | 86.0% | 84.9% | | | 78.3% | 66.6% |

³ᵃ Nothing was chosen on them. They were read four times, always with everything else finished: the first time, before `sheets` had its last two steps, 84.1% was held, then 87.5% twice, with the sheets of 1.2.0, and the last time with those of 1.2.1. The first column is version 1.2.1 and the second 1.2.0; for PHerc. 332 they are two runs, whose counts are not quite the same ([why](measurements.md#how-to-repeat-them)).

<a name="close-up"></a>
## Close up

At 260 places in that part of PHerc. Paris 4 a fibre that a person followed in the scan can be cut lengthwise. Along the fibre, the middle of what the published prediction marks stays at the same depth of the papyrus, within 19 microns, at 64% of the points,
and the sheets of AxWraps at 89%: better at 235 of the places, worse at 15. The surfaces of the other programs stay there at 73% (scrollturns), 66% (VOLUTA), 61% (sheetwalk) and 61% (TurnLinks) of the points. (`bench/closeup.py`. The lines that `surface` marks stay there at 95%; the sheets are a little smoother than they are.) The first four of those places in a random order:

![Four places in the 2.4 micron scan of PHerc. Paris 4, with the lines of the published prediction to the left and the sheets of AxWraps to the right](closeup.jpg)

*Green: the fibre. 1.15 mm from side to side. In the third, where the papyrus is crushed, both go wrong: the lines of the prediction break off, and our sheets cross each other, because the count calls the same sheet 5 on the left and 4 on the right.
The loose strips that neither of them marks, at the top of the second place and in the middle of the fourth, are not turns. A sheet of papyrus is two layers, one with its fibres lying and one with them upright; in these strips they are all upright: they are backs of sheets that have come off.*

## The team's own benchmark

The four figures by which the team judges its spiral fits of PHerc. 332 ([its page](https://dl.ash2txt.org/datasets/spiral_datasets/PHerc0332/20251211183505/README.md)). They were made to ask a fit, which has a winding everywhere. `bench/team332.py` asks surfaces, in the way that [TurnLinks](https://github.com/marttibot/turnlinks) worked out; where there is no surface, the point counts as wrong.

| PHerc. 332, all of it | 51 hand-drawn lines: points within 1/4 winding | within 1/2 | 597 held-out patches: area on one winding | 22 held-out fibres: points on a wrong winding |
|---|---|---|---|---|
| **`unroll`** | **79.3%** | **93.7%** | 81.1% | 15.5% |
| scrollturns | 75.4% | 91.6% | 81.6% | **15.0%** |
| Forrest, 24 Dec. | 71.5% | 87.0% | 79.2% | 49.5% |
| Forrest, 29 Dec. | 73.7% | 91.7% | **86.9%** | 79.8% |
| the best of the team's eleven fits, figure by figure | 60.0% | 88.0% | 75.9% | 17.2% |

On the lines ours are ahead of the others in the table by more than the margin; on the fibres they are level with scrollturns. But the lines themselves lie 18 µm beside the papyrus, all of them to the same side, as Junlong Shen [found](https://github.com/protonjls/villa/tree/pherc0332-slice-line-offset). With every one of them moved back AxWraps has 80.5% and 94.0% on them, scrollturns 80.6% and 93.2%, Forrest's unwraps 76.1% and 88.1%, 74.2% and 91.6%: level with scrollturns within a quarter of a winding, and a point ahead within half of one. (The table asks everybody's surfaces. scrollturns also makes a volume with a winding number at every place, as the fits have, and gives 83.1 and 94.4% on the lines for that one.) The patches were grown by a program on the published prediction, and the unrolls that start from it do best on them (sheetwalk: 88.1%, in the table of TurnLinks). 94% of their points lie within 19 µm of one of its lines, 52% as near to a line of ours. When our sheets (those of 1.2.0) are moved onto its lines, by up to 38 µm, the patches give 86.3%, and everything else gets worse: 70.6% and 91.4% on the lines, 19.1% on the fibres (more is worse).
TurnLinks itself moves the surfaces of another program onto fibres that people traced: with 244 of them and the surfaces of scrollturns it has 75.5, 93.1, 82.4 and 11.5%. The network that `--turns` asks has most likely learnt from fibres of this scroll, as for scrollturns and Forrest ⁵; the fits of the team do not ask it.

By the rule with which SpiraFolia, DETOUR and sheetwalk compare themselves, on surfaces that people traced on the published prediction (slices 13456-14320 of PHerc. Paris 4, where nothing was chosen), ours cover 73.9% of the points, sheetwalk's 79.5%, those of scrollturns 70.2% and of VOLUTA 67.3%; of what they cover, 93 to 95% has the right number in all four.
Moved onto the lines of that prediction ours cover 81.0%, more than any of them, but then they hold fewer of the fibres that people followed in the scan itself. Why they stay where they are: [docs/measurements.md](measurements.md).

<a name="blind-tests"></a>
## Three blind tests, the first one bad

Slices 15104-16128 of PHerc. Paris 4 were opened once, with a version that was then thought to be final: 75.2% of the pairs right, sheetwalk 92.5%,
1.1.0 56.0%. One ring near the centre was a number too high, where a sheet has come apart in two layers. What went wrong there led to the present version, which gets 93.5% on those slices. As that is
no longer blind, two other parts of the scroll were kept for the end: the second and the third row of the table. In the third, sheetwalk is ahead on the pairs that it numbers, and leaves 17% of
the points without a number. Starting from the sheets of `surface`, four of the 90 points come out wrong, one after the other in the longest group, where the sheets are pressed together: that makes
15% of the pairs. With `--turns` it is two of them, and 8% of the pairs. Starting from the published prediction, eight points are wrong, seven of them in a shorter group.

Where every number comes from, its margin, and which parts of which scrolls were used to develop the program: [docs/measurements.md](measurements.md). The scripts are in [`bench/`](../bench); they take
any wrap file and say where the annotations come from.

<a name="sheets"></a>
## The sheets that the published predictions leave out

A sheet without a line gets no number, and no program can unroll it. In forty places picked at random in each of four scrolls the published surface predictions mark 62 of every 100 sheets in PHerc. 211, 70 in 800, 72 in 1447 and 74 in 332, and `surface` marks 87, 90, 88 and 87. How many there are is taken from the count that the program makes from the scan, so these figures are as good as that count is (the next section). Where the lines that people drew tell it, in slices 1792-4608 of PHerc. 332, the published prediction marks 81 and `surface` 93. What `surface` writes is a zarr like the published ones, so whatever starts from those can start from it. In a thousand slices of PHerc. 800 `unroll` got 1,300 cm² of sheets over 137 turns that way, 828 of them seen; from the published prediction it was 1,097 cm² over 125 turns, 697 seen (both with 1.2.0).

<a name="turns"></a>
## And the turns that go with them

Where a sheet has no line over a long way a turn is missing from the count, and a program that starts from the published prediction cannot know it. Where a sheet has come apart into its two layers, a program that marks both can take them for two turns. The tables above show neither, because they follow one sheet. On the same straight ways from the core to the edge of PHerc. 211, 800 and 1447 there are, for every 100 turns that AxWraps counts from the scan, 76, 88 and 92 in TurnLinks, 82, 92 and 94 in sheetwalk, and 76, 86 and 89 in AxWraps itself when it starts from that prediction. Who is right?

Nobody has marked the turns there, but the papyrus can be weighed: every sheet on the way through a stack adds to what the scan shows. `bench/weight.py` learns what one sheet weighs at the places where all programs count the same, and finds from that how many there are at the others. Sheets counted for every 100 that are there, at places picked at random, with 90% intervals:

| | AxWraps | scrollturns | TurnLinks |
|---|---|---|---|
| PHerc. 332, where the marks of people confirm the count | 98 (96-100) | 99 (97-101) | |
| PHerc. 1447 | **105 (102-108)** | | 91 (88-94) |
| PHerc. 800 | **95 (91-99)** | | 82 (79-86) |
| PHerc. 211 | **105 (99-112)** | | 80 (75-85) |
| PHerc. Paris 4, slices 13450-14350, up to 11 mm from the axis | 103 (100-107) | 102 (98-105) | 99 (96-102) |
| the same, further out | 121 (117-125) | **104 (101-108)** | 99 (96-102) |

So TurnLinks, which starts from the published predictions, passes over sheets in PHerc. 211, 800 and 1447, most of them far from the axis, and starting from the scan there are about as many as there should be. A sheet does not weigh the same everywhere, so a difference of a few in a hundred says nothing.

![Five sheets of PHerc. 800, one after the other, each with its own fibres; and below, for five scrolls, how many sheets every program counts for every 100 that there are](layers.jpg)

*Above: a stack that I counted by eye before I knew what any program says about it: the same five sheets. Below: the table. `bench/weight.py` asks this of the sheets of any program, in any scroll, and needs no marks ([how, and by what margin](measurements.md#how-many-turns-there-are)).*

<a name="fibres"></a>
And where are they missing? `axwraps fibres` asks between every surface and the next, all over the scroll. It first learns from the surfaces themselves what one sheet looks like, and tries itself on places where the answer is known: two steps taken as one, and half a step.

![A map of a thousand slices of PHerc. 800: a strip for every wrap, grey where there is one sheet from this surface to the next, blue where two surfaces run on one sheet, red where a sheet was passed over](fibres.jpg)

| our sheets of | it sees, where two steps are taken as one | where half a step is | surely one sheet | surely two | surely half of one | it cannot tell |
|---|---|---|---|---|---|---|
| PHerc. 800, slices 11520-12544 | 87% | 47% | 77.5% | 0.2% | 2.3% | 20.0% |
| PHerc. 211, slices 8960-9984 | 91% | 66% | 87.0% | 0.2% | 2.0% | 10.8% |
| PHerc. 332, slices 1800-4500 | 81% | 23% | 61.6% | 0.5% | 1.9% | 36.0% |

The first two figures of a row say how much of what is wrong it would see; the others, what it says of our sheets. *Two*: a sheet was passed over. *Half of one*: two surfaces run on the same sheet, where it has come apart into its layers, or where the count has a turn too many. In the core of a scroll, and where the papyrus is torn, it often cannot tell. And it needs surfaces that stay on the written face of their sheet: when they do not, it says nothing at all ([more](measurements.md#what-the-fibres-say-everywhere)).

<a name="correction"></a>
**A correction (31 December).** In the outer half of that part of PHerc. Paris 4 it is AxWraps that is wrong. It has some 16 to 21 turns too many for every hundred, because it often takes a sheet that has come apart for two. scrollturns and TurnLinks count right there: of the 272 turns that people counted that far out in slices 13328-17300 the one has 271 and the other 265. Version 1.2.0 said the opposite on this page. It had counted the layers of fibres, of which every sheet has one that lies along the wrap (`bench/layers.py`), and found 0.99 of them for every sheet of ours and 1.12 and 1.15 for theirs. But that was the mean of the whole. Near the axis, where the marks of people confirm the count of all three, there are 1.09, 1.14 and 1.15: that is what a right count has in this scroll. Further out it is 0.90 for ours, 1.08 and 1.13 for theirs. In the other three scrolls the fibres and the weight say the same. What it means for the sheets: a turn too many is a piece of papyrus that is written twice, and everything outside of it has a number that is too high. The tables further up are not touched by it, because they follow lines and fibres along one sheet.

**How many of them are ours?** Most, but not all. At the places where AxWraps has two sheets and scrollturns one, the fibres of the papyrus show two in about three of ten (23 to 47%). In another part of the scroll where the counts differ in the same way, slices 15104-16128, it is about six of ten (46 to 71%). There people also counted more than 11 mm from the axis: 212 turns, in 37 groups of points. AxWraps has 224, twelve too many and none missing. scrollturns has 210, but that is five too many and seven missing.

![Four scrolls, one place of each: the scan, the lines of the published prediction, and those of surface](marked.jpg)

*One line is one sheet, except where a sheet has come apart into its two layers. Of every scroll the place in the middle of its ten, not the best one.* How the marked sheets were counted, and why not by the team's map of their density, which shows too many where they are pressed together: [docs/measurements.md](measurements.md#how-many-of-the-sheets-are-marked).

<a name="broken-corners"></a>
## Sheets that end where the papyrus does

Crushed scrolls have lost their corners in many places. Version 1.2.0 joined the ends of a sheet there, straight across all the others. No papyrus does that, so it can be asked of any program without marks of people: of the lines that a surface touches, how many run across it and not along it? Part of the surface where more than 30% of them do:

| | AxWraps 1.2.1 | 1.2.0 | TurnLinks | Forrest, 29 Dec. | sheetwalk |
|---|---|---|---|---|---|
| PHerc. 800, slices 11524-12541 | **0.6%** | 6.0% | 2.0% | 3.7% ⁶ | 4.2% ⁶ |
| PHerc. MANB, slices 8832-9344 | 0.6% | 7.0% | | | |
| PHerc. 332, all of it | 0.6% | 2.2% | | | |

Our sheets are cut by this very rule, so that they do well by it is no proof. Is the papyrus found again behind the break? In PHerc. MANB 82.3 of every 100 pieces of papyrus with a number lie on the sheet of that number now, 79.1 before. In PHerc. 800 it is a point less, 83.6 and 84.7: where most is cut, some good papyrus beside the breaks is left out with the bad. And on the lines that people drew next to nothing is lost by it: the table above. [How it is measured](measurements.md#broken-corners).

⁶ Six of his strips and forty of its windings, those of the outer part.

## A whole scroll, without losing a turn

Where sheets are pressed together, whatever follows them loses a turn sooner or later, and every number further out is one off. A line that goes around the scroll a few times does not notice. The team's hand-made
anchors do: 194 fibres of PHerc. 332, tied to absolute turns. `number --turns` and [scrollturns](https://github.com/NikhilGogu/scrollturns) keep the count from winding 12 up to the edge. ⁵

With `--joints`, since version 1.4.0, most of the core is right as well. The scroll was glued there, and the layer too many had been counted as a turn; the fibres of the papyrus say where that is ([where the scroll was glued](measurements.md#where-the-scroll-was-glued)): of the points in windings 0 to 12, 93 of every 100 were on a wrong turn, and now 4 are. The pictures below are of version 1.2.0.

![PHerc. 332: turns lost from the core to the edge by six programs, against the anchors of the team](turns.png)

*The last column is only 39 anchors, on two fibres at the very edge; with `--turns` half of them are on their turn.*

![One slice of PHerc. 332 through the sheets of every program, with the anchors of the team on top](slice.jpg)

And one of the places where a turn gets lost, in that same slice. A and B are two anchors half a millimetre apart on one fibre, so they lie on one sheet: the sheet through A has to go through B.

![The sheet through A in four programs: in two of them it also goes through B](jump.jpg)

⁵ The settings of `--turns` were chosen on this scroll, looking at these fibres, on slices 1792-4608 and, for the core, on all of it; 22 that the team holds out were left aside and read only at the end (last column). The network has most likely learnt from fibres of this scroll:
the settings in its checkpoint name a set `s3_sd2_traced`, and Scroll 3 is PHerc. 332. That goes for the other programs that ask it too, scrollturns and Forrest's. Forrest McDonald's unwraps are published with the ink read on them, and for reading a lost turn matters little; for the order of the text, and for a fit, it does. What the anchors on a wrong turn are, where no turn is lost, is in [docs/measurements.md](measurements.md).
