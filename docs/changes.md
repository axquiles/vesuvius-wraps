# What changed

## 1.4.1

*January 2, 2027, 11:18 (Pacific time)*

Two repairs to `--joints`. No number changes.

* **It reads the scan five times as fast** over the internet. It took one cube of 128 voxels after another, and fetched what lies between two cubes again for each of them; now it reads eight blocks at once, of 2 x 2 x 8 cubes each. Behind the core of PHerc. 332 that is 6.2 cubes a second instead of 1.1, on a line of some 200 Mbit/s: a little over twenty minutes instead of two hours for its 8,146 cubes.
* **What it has seen is used again.** Version 1.4.0 refused to (*"has what was seen in another region, or behind other lines"*), after counting, when a large scroll was stopped there and started again, or when `--known` was added to `--joints` in the same folder. Two counts of a large scroll are not the same to the last line, because the sums of many threads are rounded in another order, and one line more or fewer in the core was enough. Now what was seen is kept line by line, and only what is missing is looked at. A `joints.npz` of 1.4.0 goes on being used.

## 1.4.0

*January 2, 2027, 09:08 (Pacific time)*

**Where the scroll was glued (`number --joints`, `unroll --joints`).** A roll is made of sheets some 17 cm long ([a public list of their joints](https://huggingface.co/datasets/andreashad/kollema-windings), by AndreasHad), and where one ends the next lies over it for a centimetre. Far from the core that is a small part of a turn, and everything around it says that both layers are one. In the core it can be half a turn; and in PHerc. 332 the sheet that begins there has come apart into its two layers over the other half. So there is one line too many all the way round, from top to bottom, and no relation between the lines is broken by counting it. AxWraps did so until now, and so do scrollturns, sheetwalk and the first of Forrest's two unwraps.

The fibres tell. On the way from the written face of one turn to that of the next they have to stand upright somewhere: that is the back of the sheet. In a joint they do not, as if every sheet had been made with a face one centimetre longer than its back and stuck to the next one by that rim. (Both ideas are Axel's: to ask the fibres, and the rim.) So behind every line of the core, where a turn is shorter than 45 mm, the scan is asked at 25 depths which way the fibres run. One place says little; but a joint is straight, and as high as the scroll. So what is seen is averaged over tall and narrow pieces of the unrolled scroll, and compared with what the same sheet shows to both sides. Where less than half of the usual back is seen, or of the usual face, nothing is said any more about those two lines being a turn apart, and everything is solved again. In a region less than 25 mm high nothing is changed: there a gap between two fibres looks like a joint. Nor where so many backs are missing that it must be the fibres that cannot be seen, as in the core of Scroll 1, where the rule [would have done harm](measurements.md#where-the-scroll-was-glued).

It has to be asked for: in PHerc. 332 it puts the core right; in the cores of three other scrolls where it was tried it stops itself twice, and once, in PHerc. 1451, it changes little, for the better in most of what was measured and for the worse in one thing ([all of it](measurements.md#where-the-scroll-was-glued)). So ask for it, and compare: what was made without it stays where it is.

![The core of PHerc. 332, unrolled: before, what the fibres show, and after](joints.jpg)

| PHerc. 332, points on the 172 fibres that people followed | on a wrong turn: all | turns 0-12 | 12-30 | 30-54 | 54-70 | fibres with more than half of their points wrong |
|---|---|---|---|---|---|---|
| before (1.3.0) | 12.0% | 92.6% | 3.8% | 2.4% | 22.7% | 31 of 172 |
| now | 5.4% | 4.2% | 1.5% | 1.9% | 22.4% | **13** |

The program was not told about any of these fibres. On the 51 lines that the team drew across the scroll 91.5% of the points had the right number before, and 91.6% have it now ([all of it](measurements.md#where-the-scroll-was-glued)). Its sheets, made again from that count, lie as close to the papyrus as before (83.9% of the points of the fibres are within 4 voxels of the sheet of their turn, 83.7% before), and fewer of those points are on the sheet of another turn (8.5%, 13.6% before). One thing is a little worse: of the patches that the team holds out 80.2% of the area lies on one winding, and 81.0% did before.

**What people know (`number --known`, `unroll --known`).** Somebody has followed a few fibres around the scroll, or counted the sheets along a line. The program now takes those numbers, as many or as few as there are, and solves everything again together with them: point collections of VC3D, the anchors of the team's spiral datasets, or a text file with one mark to a line ([how to write it](usage.md#what-people-know)).

A few marks that only speak for the places where they were made do not help much: each place is corrected, like a dent, and the rest of the scroll stays as it was. So a mark speaks for all of its turn as well, up and down the scroll, as far as the next mark on it; softly, so that the lines decide where its word ends. Measured without `--joints`, and on the fibres that the program was *not* told about:

| PHerc. 332, fibres that people followed | on a wrong wrap for more than half of their length: before | after | share of every fibre on a wrong wrap: before | after |
|---|---|---|---|---|
| four fifths of the 172 are given and the others asked, five times | 31 of 172 | 5 | 20.5% | 6.4% |
| nine are given, the other 163 asked | 29 of 163 | 6 | 20.4% | 7.2% |
| all are given, and asked again | 31 of 172 | 1 | 20.5% | 1.1% |

What the nine fibres leave is at the edge of the scroll, in loose pieces that only a mark on them can place. Between two marks nobody knows where a turn too many lies, and it is taken out where that breaks the least. At the end the program says which lines of marks are still on another turn than they should be, because the mistake can be theirs. TurnLinks [had shown before](https://github.com/marttibot/turnlinks-data) that a handful of fibres is enough, on our sheets of this scroll.

**On Windows, two mistakes less.** A run could stop with "permission denied" when one of its processes read a block that another one was just writing. And a result with a name that Windows keeps for itself, like `con.npz`, was lost without a word; now that is said before the work begins.

**The rest is as it was:** without `--joints` and `--known` every number, sheet and picture is that of 1.3.0.

## 1.3.0

*December 31, 2026, 20:37 (Pacific time)*

**Where was a sheet passed over? (`fibres`)** A count can be wrong without anything in its numbers showing it. The papyrus shows it: a sheet is one layer of fibres that run along the wrap and one of upright ones, so between two surfaces that follow each other they have to lie, stand up and lie again, once. Twice, and a sheet was passed over; half of it, and both surfaces run on one sheet. `axwraps fibres sheets/ -o fibres.png` asks that everywhere, and writes a map, the places as points for VC3D, and next to every surface how many sheets there are to the next one. Nobody has to mark anything: what one sheet looks like it learns from the surfaces themselves, most of which are right. It corrects nothing, it shows where to look; and it says how much of what is wrong it would see.

![What the fibres do between one surface and the next: one sheet, two, and half of one; and a map of a thousand slices of PHerc. 800](fibres.jpg)

**The count that breaks the least (`number`).** The numbers of all patches are solved for at once, for the count that breaks the least of what they say about each other. The solver used until now stopped before it got there: what is known at one end of a sheet did not reach the other end in time, and where many sheets are off by one together nothing moved them any more. The new one gets there, without a graphics card: under eight minutes for the 4.5 million patches of a thousand slices of PHerc. 800, on a processor with ten cores. This is for the marks of `surface`, so for everything that `unroll` does with a graphics card. From a published prediction (`unroll --quick`, or `number --scroll`) the count stays as it was: those predictions leave whole sheets out, and there the count that breaks the least is not the best one ([measured](measurements.md#the-same-relations-solved-to-the-end)).

**One sheet that looks like two (`number --turns`).** Where sheets are pressed together the second network is asked with the scan enlarged, and then it sees two sheets in one that has come apart into its two layers. So with the marks of `surface` a cube where it counts more than 1.3 times the turns that the team's map of the density of the sheets has is no longer believed: one of eight in PHerc. 800, one of six in PHerc. 332.

| right, of every 100 | 1.2.1 | 1.3.0 |
|---|---|---|
| 1,040 pairs of traced patches of PHerc. 211, 800 and 1447: the number of turns between them | 94.6 | 96.1 |
| ... PHerc. 211 | 99.1 | 99.1 |
| ... PHerc. 800 | 88.7 | 91.1 |
| ... PHerc. 1447 | 97.9 | 100.0 |
| PHerc. 332, points of the 51 hand-drawn lines: the number of their wrap | 91.4 | 91.5 |
| ... anchors on its 172 fibres | 77.5 | 77.5 |
| PHerc. Paris 4, slices 13328-14448, pairs of points that people counted | 100.0 | 100.0 |
| PHerc. Paris 4, points of 313 fibres within 38 µm of the sheet of their turn | 85.0 | 85.1 |
| PHerc. 332, the same for the 51 lines | 92.7 | 92.8 |
| ... and for the 172 fibres | 83.8 | 83.7 |
| the team's benchmark of PHerc. 332: lines within a quarter of a winding | 79.3 | 79.5 |
| ... within half a winding | 93.7 | 93.8 |
| ... patches, area on one winding | 81.1 | 81.0 |
| ... fibres on a wrong winding (less is better) | 15.5 | 15.4 |
| PHerc. 1592, a stack of flat layers: points of the layers of PHYLLO, layer by layer, on a single one of ours ᵃ | 87.5 | 86.7 |

ᵃ PHYLLO is another program, not people, and where the two part either can be wrong. Of its 91 layers 21 agree better with ours than before and 17 worse; on the mean of the layers that is no difference (-3.0 to +1.5 points).

It is the count along a sheet that gains. The sheets of PHerc. 332 and Paris 4 are as good as before: nothing that people drew or followed there got worse by more than 0.2 points. How the limit was chosen, and what each of the two changes does alone: [measurements](measurements.md#the-same-relations-solved-to-the-end).

**What it does not put right:** the turns too many in the outer half of that part of PHerc. Paris 4. The count has as many there as before ([results](results.md#correction)).

**The graphics card is free sooner.** `sheets --turns` lets go of its memory when the network has said what it has to say, and not when the last sheet is written.

To count an old run again, delete `wraps.npz`, `gaps/`, `sheets/` and `unrolled.jpg` in its folder, and give the same command: what the two networks have said is kept.

## 1.2.1

*December 31, 2026, 11:00*

**A sheet ends where the papyrus is broken.** Crushed scrolls have lost their corners in many places. The sheets come to the break, end there, and go on behind it, and `sheets` used to fill that in like any other gap: straight across, through all the sheets that lie in between. In the picture it looked like the grain of wood, at the same place of every turn. No papyrus goes through its neighbours. So now every place of a sheet is held against the lines around it, whatever their number: where more than 30% of those that it touches run across it and not along it, or where there is none within a quarter of a millimetre, the sheet ends, and it goes on where it is back on its own line.

**Both sides of a broken corner.** Behind the break the same papyrus was often lost. Nothing says how far it is from one end of a sheet to the other, so the two sides, which lie back to back there, got the same angles along the turn, and a table that has room for one place at each angle mixed them. Now such corners are found, by the faces that look the other way round, and the angle goes on across them by as much as the two ends are apart; each is tried, and kept only if with it more of the papyrus falls into its place. In the picture the gap is as wide as the same corner in the nearest sheet that still has it, the pieces on both sides stay at the same height, and where the scan shows only air nothing is painted.

![A broken corner of PHerc. MANB, with the sheets of 1.2.0 and of 1.2.1](broken.jpg)

| | surface that runs across other sheets: 1.2.0 | 1.2.1 | papyrus with a number that lies on its sheet: 1.2.0 | 1.2.1 |
|---|---|---|---|---|
| PHerc. 800, slices 11520-12544 | 6.0% | 0.6% | 84.7% | 83.6% |
| PHerc. MANB, slices 8832-9344 | 7.0% | 0.6% | 79.1% | 82.3% |
| PHerc. 332, all of it | 2.2% | 0.6% | 91.6% | 91.3% |

In PHerc. 800, where most had to be cut, the cut also costs a point of the papyrus that was in its place: beside a break some good lines are left out with the bad ones (and on the sheet of another number lie 6.2% now, 7.9% before). TurnLinks has 2.0% in the first column of PHerc. 800. `bench/across.py` asks it of any surface ([how](measurements.md#broken-corners)). On the lines and fibres that people followed the sheets are as good as before: 85.0% of the points in PHerc. Paris 4 (85.2% in 1.2.0), and in PHerc. 332, from one and the same count, 83.8% on the 172 fibres (83.8%) and 92.7% on the 51 lines (91.5%). (What the lines gain is the half voxel below.) Two of the four figures of the team's benchmark of that scroll, asked for the same count, get a little worse: the patches from 81.8% to 81.1%, and the fibres on a wrong winding from 15.0% to 15.5%; the two of the lines get better, from 77.0% to 79.3% and from 92.7% to 93.7%. ([the table](measurements.md#the-four-figures-by-which-the-team-judges-its-spiral-fits))

**Half a voxel.** `--mesh-scale 4`, which `unroll` uses for scans that are four times finer, multiplied the coordinates by four and left out that the middle of a voxel is not its corner. The sheets lay 1.5 voxels of the whole scan, 3.6 micrometres, too far towards 0 along every axis. Now they do not, and `meta.json` says so (`mesh_offset`); `check`, `picture` and the scripts in `bench/` read the old files as they are.

**Up to eight pieces of a wrap** are written instead of four. A twisted scrap from the core that would lie more than a thousand voxels above or below the sheets beside it is left out of the picture, which it only made taller; the log says so, and the scrap is written as a surface all the same. And a few places that hang together with nothing, alone in a hole of a sheet, are left out of the surface: laid flat they could land anywhere, and now and then the program stopped there (`Factor is exactly singular`).

**A correction.** Version 1.2.0 said that scrollturns and TurnLinks pass over sheets in PHerc. Paris 4. They do not. More than a centimetre from the axis it is AxWraps that is wrong there: it has some 16 to 21 turns too many for every hundred, because it often takes a sheet that has come apart for two ([how that was found](results.md#correction)). In PHerc. 211, 800 and 1447 what was said of TurnLinks holds, by another way of asking as well: `bench/weight.py` weighs the papyrus, and `bench/layers.py` can be asked near the axis and far from it one at a time (`--from-axis`).

The numbers are those of 1.2.0: `surface`, `number` and `join` have not changed, so those turns are still there; they are the next thing to put right. To get the new sheets from an old run, delete `sheets/`, `gaps/` and `unrolled.jpg` in its folder and give the same command again.

## 1.2.0

*December 30, 2026*

**All of it with one command (`unroll`).** `axwraps unroll PHerc0332 folder/` goes from the scan to the whole scroll unrolled. It runs `surface`, `number --turns`, `sheets --turns` and `picture`, prints each of them first as anybody would type it, and goes on where it was stopped.
A graphics card with 8 GB is enough, on Linux or on Windows. Without one, or with `--quick`, it starts from the published prediction and leaves the networks out.

**The scroll in one picture (`picture`).** Until now the sheets were flat, each on its own. `picture` lays them side by side, from the outer end of the scroll to its core, and reads the scan along all of them, from the side of the text. The last edge of one turn and the first of the next are the
same line of the papyrus, and that says where each sheet goes.

**Turns that were lost (`number --turns`).** On the 51 lines of PHerc. 332 this program did well, and it had lost three turns before it got to them: a line that goes once around the scroll does not notice. The hand-made anchors of the
team, 194 fibres tied to absolute turns, do. `--turns` asks the team's winding surface model where the sheets are pressed together, with the scan enlarged twice, and the lost turns are back:

| turns of PHerc. 332, usual error against the anchors | 12-39 | 40-47 | 48-55 | 56-63 | points on their wrap, 51 lines | 154 fibres |
|---|---|---|---|---|---|---|
| `number` | 0 | -1 | -2 | -3 | 92.5% | 71.7% |
| `number --turns` | 0 | 0 | 0 | 0 | 91.7% | 75.7% |

**Sheets that the prediction leaves out (`number --turns` again).** Where the sheets have room turns get lost too. In some corners the published predictions leave out one sheet after the other, and the lines that are left look like neighbours: nothing in the prediction tells, and every sheet that goes through such a corner is one off, or two, from
there on. The network looks at the scan, not at the prediction. So when the count starts from a published prediction it is asked wherever the sheets have room as well, with the scan as it is; and there it is believed only about patches that are
near to each other, because the further it counts the more often it is wrong, and not in a cube where it counts clearly fewer turns than the published map of the density of the sheets. ATLAS patches of thirteen scrolls that are on their wrap, and pairs of patches, up to some centimetres apart on one sheet, with the right number of turns between them:

| | patches, all points | patches, where all have a number | pairs | pairs more than 2 cm apart |
|---|---|---|---|---|
| `number` | 88.0% | 92.0% | 75.6% | 37.8% |
| `number --turns` | 89.5% | 93.3% | 83.2% | 56.6% |
| sheetwalk | 81.5% | 91.3% | 78.6% | 55.1% |

**Sheets that were missing (`surface`).** The published predictions leave sheets out where they are pressed together, and whoever counts on
them loses a wrap there. `surface` marks a scan again with [`atlas-mini-h-3d-ink-prize`](https://huggingface.co/Qualzz20/atlas-mini-h-3d-ink-prize)
(Samir Lerognon, MIT), a network that is not ours, and writes a zarr for `number --surface`. In forty places picked at random in each of PHerc. 211, 332, 800 and 1447 the published predictions mark 62 to 74 of every 100 sheets, and `surface` 87 to 90
([measurements](measurements.md#how-many-of-the-sheets-are-marked)). `number` now says how many lines there are for every 100 sheets of the team's map of their density, and warns when many are missing. In PHerc. 211, 800 and 1447 the count then holds much further: of the pairs of ATLAS-30K patches that this network has not learnt from 94.6% have the right number of turns between them, 87.7% from the published prediction, 82.8% in sheetwalk ([measurements](measurements.md#starting-from-the-scan)). In a thousand slices of PHerc. 800 there are 1,300 cm² of sheets then, 1,097 before.

![The same place of a scan: the published prediction leaves sheets out, the newer network finds them](surface.jpg)

*Two places of slice 8450 of PHerc. Paris 4.*

**A second look where the sheets are close.** Where they are less than ten voxels apart, `surface` looks again at the same place 1.5 times as large, and that answer counts.
With it 92.7% of the points on the 51 lines of PHerc. 332 are on their wrap, without it 89.6%. That the sheets of this scroll come apart when the scan is enlarged is not
our finding: it is in the notes of [scrollturns](https://github.com/NikhilGogu/scrollturns), by Nikhil Gogu. `--close` sets the distance, and 0 turns it off. In some published scans the air around the papyrus has not been cut away, and the network sees lines in its noise: cubes of air are skipped (`--air`).

**Contacts are doubted.** Two patches that touch used to be one sheet. In a crushed scroll some contacts are bridges between two sheets, and a few of them are enough to
give a whole stretch the number of its neighbour. Now a contact weighs less when one patch lies off the plane of the other (measured in sheets, not in voxels), when they share
little of the edge between them, and when the patches beside them do not touch as well. What to measure was learnt where the wraps were counted by hand; the idea came from reading
how scrollturns joins its pieces, only where many points agree.

**How many sheets fit in a gap.** Whether the next line is the next wrap, another layer of the same sheet, or two wraps away because one is missing used to
depend on how far it is. But within one scroll the distance between neighbouring wraps changes by a factor of two (PHerc. Paris 4: 17 voxels near the centre,
9 outside). The team also publishes a map of the *density* of the sheets for most scrolls (the `grad_mag` of [lasagna](https://github.com/ScrollPrize/villa/tree/main/lasagna)).
Between two lines that are neighbouring wraps it adds up to one, wherever they are; to about two when one is missing, and to a half when they are layers of one sheet.

**Along the grain.** Where the lines stop, the scan still shows which way the layers run. From every patch the program walks along them and looks which line it
comes to. A walk counts when the walks around it arrive at the same line.

**Rounding.** The solution is computed with real numbers and then rounded. A part that hangs together with the rest only loosely can lie halfway between two wraps,
and where the halves are cut decided whether a whole ring came out right. Now several places are tried, and the one that breaks the fewest relations stays.

**Whole sheets.** `sheets` fills what is not seen, following the direction of the layers. In 1.1.0 those parts were holes or straight bridges. A gap is seldom empty, though: often the prediction has a line there that
got no number, or the number of the sheet beside. A sheet that passes right next to such a line now takes it. And in broken papyrus, where only scraps of the line are left, the sheet is drawn to the scraps of its own wrap
instead of being laid evenly between what is seen on both sides: of the points on the 172 fibres of PHerc. 332 that lie in such places it holds 60% now, and 52% without. And there is a point every five voxels, where 1.1.0 had one every ten that was itself interpolated (`--step 10` for files
a quarter as large).

**A second opinion in the gaps (`sheets --turns`).** The network that `number --turns` asks how many turns there are also sees where the sheets run, and it sees it where the prediction has no line at all. `sheets --turns` asks it in
every cube that has a gap. The lines that are seen in the cube tell which of its numbers is which, and the sheet is drawn to the place where it has that number. A line that it finds on another sheet is let go. Points on the sheet of their turn, within 4 voxels:

| | the 51 lines of PHerc. 332 | its 172 fibres | the 22 that the team holds out | PHerc. Paris 4, 313 fibres, slices 13360-14416 |
|---|---|---|---|---|
| gaps filled along the layers | 90.6% | 81.6% | 84.1% | |
| and drawn to the scraps of their lines | 91.7% | 83.4% | 86.0% | 84.3% |
| `sheets --turns` | 92.7% | 85.2% | 87.5% | 85.2% |
| scrollturns | 88.8% | 82.9% | 84.9% | 67.4% |

**Where on its turn a point is.** Every surface that `sheets` writes has one more picture, `turn.tif`: the wrap number at each point plus the part of the turn that has been made there. It is what
[scrollturns](https://github.com/NikhilGogu/scrollturns) and the spiral fits write too, so that the sheets of several programs can be laid side by side, or measured with the same script (`bench/held.py`).

**Into VC3D.** `sheets --mesh-scale 4` writes sheets that were numbered on level 2 of a scan in the voxels of the full scan, and `umbilicus.json` is now in the form that the team's object store reads as well.

**More ways to measure.** `bench/` had one script. Now there are ten: `closeup.py` for how closely a prediction or a surface keeps to a fibre, `fibres.py` for the lines and fibres that people drew, `anchors.py` for fibres that are tied to absolute turns (it says where turns get lost), `atlas.py` and `pairs.py` for the patches of ATLAS-15k and for pairs of ATLAS-30K patches far along one sheet, `held.py` for how many points of hand-drawn lines are on the surface of their own turn, by the rule that scrollturns published, `team332.py` for the four figures by which the team judges its spiral fits of PHerc. 332, asked of the surfaces of any program, `marked.py` for how many of the sheets a prediction marks, and `layers.py` for whether a count passes over sheets: it asks the fibres of the papyrus, in any scroll and without marks. All but `marked.py` take the results of other programs as well.

**The axis of a scroll that has none published.** For eleven of the scrolls the team has published the umbilicus of the scan that its prediction was made on. In the others the program looks for the place that the sheets go round, and it did that in every slice by itself. In a crushed scroll the answer can be one end of
the core in one slice and the other end in the next: in PHerc. 1545 the axis jumped by more than a centimetre between two slices that are a millimetre apart. The numbers do not suffer from it. The sheets do: `sheets` lays them out by the angle around the axis, and where the axis jumps nothing fits together any more. Now it is
chosen in all slices together, and that it leans has its price. 256 slices of three scrolls, each across such a jump:

| | before | now |
|---|---|---|
| PHerc. 814, slices 9728-9984 | 78 pieces, 15.2 cm², 59% of it seen | 137 pieces, 51.7 cm², 73% |
| PHerc. 1218, slices 11264-11520 | 56 pieces, 6.5 cm², 40% | 211 pieces, 86.7 cm², 76% |
| PHerc. 1545, slices 10496-10752 | nothing | 209 pieces, 71.5 cm², 75% |

![256 slices of PHerc. 1218, unrolled with the axis as it was found before and as it is found now](axis_1218.jpg)

*256 slices of PHerc. 1218, from the same numbers. Left with the axis as it was found before, right as it is found now.*

**Flat pieces (`unroll --flat`).** `number --flat` counts the layers of a piece that is no scroll but a stack of flat layers. `sheets` could do nothing with such a count until now: how far a line goes along its layer was taken from the whole turn that the sheets of a scroll make, and here there is none.
Now `unroll --flat` goes from a scan to one flat surface per layer, and to a picture of them one after the other. Tried on 1,024 slices of PHerc. 1592, scanned in December 2026, for which no surface prediction has been published: 89 layers, 246 cm², 36 minutes, and 87.5% of the points of [PHYLLO](https://github.com/AndreasHad04/herculaneum-stacks)'s layers there lie, layer by layer, on a single one of ours.

**The better of two scans.** Six scrolls have a surface prediction for more than one scan. `--scroll` took the oldest of them, although its help said the newest. Now it takes one that shows the whole scroll, one with published maps of its layers before one without, and of those the finest; it says which one, and `--volume` takes
another. That is a new choice in two scrolls, PHerc. 139 and 814, and for the first it matters: counted on its scan of 2.4 µm instead of the one of 9.4 µm, 88.9% of the pairs of patches far along one sheet have the right number of turns between them, and 74.3% before, both without `--turns`. In PHerc. 814 it makes no
difference. In PHerc. 841, 846A and 1203 the finer scan shows 3.6 cm of the scroll and the other one all of it, so there the choice is what it was; and in all thirteen scrolls of the 2027 Grand Prize it is the scan that its rules allow.

**Points near the face of a block.** `Wraps.at` looked for the nearest line only inside the block of 256 voxels where the point is: a line just across its face was not found, or another one was taken for it. Now it looks on the other side too.

**Mistakes of 1.1.0 that are put right.**

* It said that it runs with Python 3.10; `vc-delta3d`, which it needs, asks for 3.12. So does this version, and it says so.
* When a connection broke, a download waited for ever. Now it tries again.
* Some published umbilici have single points far from where the ones before and after them are (PHerc. 211, 800, 813 and Paris 4). They moved the axis with them over up to a thousand slices. Such points are left out.
* A region with a single sheet in it stopped with an error.
* `check` stopped with an error when a part of a surface that lies on another sheet had nothing with a number around it.
* Two runs at the same time could trip over each other in the folder where the downloads are kept.
* A prediction that was made on the full scan can be read at a coarser level of its own (`....zarr/2`). The level was taken from its name alone, so the axis and the maps of the scan were laid four times off.
* `join` treated flat pieces as if they were wound.

## 1.1.1

*December 29, 2026*

The name: `vesuvius-wraps` is now `axwraps`. The old address and the old command still work. Nothing else changed.

## 1.1.0

*December 26, 2026*

`join`: one count out of several.

## 1.0.0

*December 25, 2026*

`number`, `sheets`, `export`, `check` and `draw`.
