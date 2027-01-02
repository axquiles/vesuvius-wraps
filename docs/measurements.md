# Where the numbers come from

All programs are asked in the same way, at the same points. A point gets the number of the nearest line, at most 6 voxels away. A wrap number changes where a turn ends, at a different angle in every program,
so what is compared is *number plus angle*, which grows evenly along a sheet and does not depend on where a program ends its turns, on its sign, or on where it starts to count. The ranges are 90% intervals:
the groups of points, not the points, are drawn again 4,000 times, because the points of one group are right or wrong together.

## Every row of the table

### PHerc. 332: the 51 lines of the team

`bench/fibres.py`. Each line runs along one sheet for about three turns (z 1870 to 4420). They are the ones with which the team scores its spiral fits, and the rule is the one of the team (`eval/slice_eval.py` in that dataset):
a point is right if it lies less than half a wrap from the median of its line.

| | points with a number | right, of those | right, of all points |
|---|---|---|---|
| 1.2.0 with `surface` | 99.0% | 92.7% | 91.8% |
| 1.2.0 with `surface` and `--turns`, counted on the whole scroll | 99.0% | 91.7% (90.9-92.5) | 90.8% |
| 1.2.0 | 96.5% | 84.1% (82.8-85.4) | 81.2% |
| 1.2.0 with `--turns`, without `surface` | 96.5% | 84.6% (83.3-85.9) | 81.6% |
| 1.1.0 | 96.4% | 81.4% (80.2-82.5) | 78.5% |
| scrollturns 0.1.0 | 96.2% | 94.0% | 90.4% |
| sheetwalk 1.1.0 | 78.5% | 76.8% (75.1-78.3) | 60.3% |
| the team's best fit (FR20), as published | | 88.0% | |

### PHerc. 332, the whole scroll: turns that were lost

`bench/anchors.py`. A line that goes a few times around the scroll does not notice a turn that is lost between two lines. The anchors of the team do: points on fibres that people followed by hand and tied to each other from the core to the edge, each with
its winding. The rule is the one of scrollturns ("The count over the whole roll"): one shift is free for the whole scroll, and a point is wrong if its number is half a winding off or more. 172 fibres, windings 1.5 to 64.5:

| | points with a number | off, of those | off, of all points | off, from winding 12 outwards | off, each point with the ten around it | whole turns off, as a rule, in windings 12-39 | 40-47 | 48-55 | 56-63 |
|---|---|---|---|---|---|---|---|---|---|
| `number --turns --joints`, with `surface`, 1.4.0 | 95.0% | 17.3% (14.9-19.9) | 21.5% (18.5-24.5) | 17.3% (14.8-20.0) | 9.3% (7.4-11.5) | 0 | 0 | 0 | 0 |
| the same, asked on its sheets | 92.0% | **14.6%** (12.4-17.1) | **21.4%** (18.4-24.7) | 14.7% (12.3-17.2) | **8.5%** (6.7-10.5) | 0 | 0 | 0 | 0 |
| without `--joints`: 1.3.0 | 95.0% | 22.1% (18.8-25.8) | 26.0% (22.4-30.0) | 18.0% (15.5-20.7) | 15.2% (11.9-18.9) | 0 | 0 | 0 | 0 |
| the same, asked on its sheets | 92.4% | 19.0% (15.8-22.7) | 25.2% (21.4-29.3) | 15.0% (12.7-17.5) | 13.6% (10.4-17.3) | 0 | 0 | 0 | 0 |
| `number --turns`, with `surface`, 1.2.0 | 95.0% | 20.6% (17.3-24.1) | 24.5% (20.9-28.5) | 16.4% (14.0-19.0) | 13.6% (10.4-17.2) | 0 | 0 | 0 | 0 |
| that one, asked on the sheets of `sheets --turns` | 92.6% | 17.7% (14.6-21.3) | 23.8% (20.1-27.9) | 13.6% (11.5-16.0) | 12.1% (9.1-15.7) | 0 | 0 | 0 | 0 |
| `number`, with `surface` | 95.0% | 54.7% (47.7-61.8) | 57.0% (50.2-63.7) | 52.8% | 52.0% | 0 | -1 | -2 | -3 |
| scrollturns 0.1.0, on its sheets | 90.9% | 16.7% (13.6-20.4) | 24.3% (20.6-28.5) | **12.4%** (10.3-14.8) | 11.4% (8.4-15.1) | 0 | 0 | 0 | 0 |
| Forrest's unwrap of 24 December | 90.1% | 48.7% (42.0-55.5) | 53.8% (47.5-60.1) | 46.9% | 47.7% | 0 | -1 | -1 | -2 |
| Forrest's unwrap of 29 December | 89.4% | 72.3% (65.3-78.9) | 75.3% (68.9-81.2) | 75.8% | 70.9% | 0, from 24 on -1 | -3 | -4 | -5 |
| sheetwalk 1.1.0 | 76.2% | 61.5% (55.6-67.5) | 70.7% (66.1-75.3) | 60.3% | 55.7% | 0 | -1 | -2 | -3 |

Where two sheets touch, a mark can lie nearer to the line of the next sheet than to that of its own, and single points come out one turn off with those before and after them right. That is not a lost turn, and the last column of percentages leaves it out: the middle value of
each point and the ten around it on its fibre. What is left in the rows of 1.2.0 and 1.3.0 and in that of scrollturns is mostly in the core, windings 0 to 12, where the marks and the programs differ by one turn, and at the very edge. With `--joints` it is the edge alone.

**Why all but one were a turn off in the core.** Between windings 11 and 13 there is one more layer of papyrus than there are turns, all the way around and at every height. From one mark to the one a turn further out there is twice as much papyrus as anywhere else in the core
(the brightness of the scan above that of air, summed up on the way: 1,800 to 2,200, and 900 to 1,100 from winding 5 to 10 and from 14 to 20), also between two marks on one and the same fibre (three fibres, followed by three people). So the marks are right, and what the
programs count there is not a turn. It is a joint: where two sheets of papyrus were glued together, one lies over the other for a centimetre, half a turn at that radius; and over the other half the sheet that begins there has come apart into its two layers, so that the line too many goes on. [The fibres show it](#where-the-scroll-was-glued).

**The rows with `--turns` are not blind.** The settings of `--turns` were chosen on slices 1792-4608 of this scroll, looking at these fibres, and that it is not asked in the core, on all of it.
Outside those slices 19.9% (16.8-23.6) of the points with a number are off in the row of 1.2.0 and 24.3% of all; scrollturns 15.6% and 23.5%. 

**The slice in [results.md](results.md)** is slice 1440, with the 1,038 anchors that are at most 100 slices away, and for every program the one shift that is free for the whole scroll. On their turn are 84.2% of them with `--turns` and 37.0% without, 82.9% in scrollturns, 42.7% and
27.1% in Forrest's two unwraps, 25.0% in sheetwalk. Of the 621 from winding 40 outwards: 89.5% and 10.0%, 87.1%, 20.3% and 0.3%, 9.0%. `--turns` is asked on its surfaces there, not on its numbers. It is one of the heights with the most anchors on the outer turns
(638 at most, at slice 1500).

**The 22 fibres that the team holds out were read once for this table, at the end,** with the finished count, windings 6.4 to 62.5:

| | points with a number | off, of those | off, of all points | off, from winding 12 outwards | off, each point with the ten around it | whole turns off, as a rule, in windings 16-39 | 40-47 | 48-55 | 56-63 |
|---|---|---|---|---|---|---|---|---|---|
| `number --turns`, with `surface` | 95.7% | 20.0% (12.7-29.4) | 23.4% (15.7-33.4) | 16.2% (11.4-22.8) | 12.0% (5.4-21.4) | 0 | 0 | 0 | 0 |
| `number`, with `surface` | 95.7% | 39.3% (23.9-56.7) | 41.9% (27.1-58.7) | 36.5% | 35.7% | 0 | 0 | -2 | -3 |
| scrollturns 0.1.0 | 93.2% | **15.7%** (8.8-24.9) | **21.4%** (13.7-31.2) | **11.7%** (7.5-17.3) | 9.7% (3.4-19.0) | 0 | 0 | 0 | 0 |
| Forrest's unwrap of 24 December | 92.4% | 33.4% (18.8-50.2) | 38.4% (23.9-55.2) | 30.3% | 30.9% | 0 | 0 | -1 | -2 |
| Forrest's unwrap of 29 December | 92.0% | 64.0% (52.0-77.1) | 66.8% (55.7-79.0) | 65.4% | 60.4% | 0 | -2 | -4 | -5 |
| sheetwalk 1.1.0 | 77.0% | 50.1% (37.7-64.4) | 61.6% (51.5-72.8) | 48.5% | 41.1% | 0 | 0 | -2 | -3 |

The network that `--turns` asks has most likely learnt from fibres of this scroll: the settings in its checkpoint name a set `s3_sd2_traced`, and Scroll 3 is PHerc. 332.
That goes for scrollturns and for Forrest's unwraps too, which ask the same network.

### Where the scroll was glued

`number --joints`, asked with `bench/known.py`. The marks are the anchors of the team, 20,930 points on 172 fibres that people followed through PHerc. 332; the program was not told about any of them. A point is wrong as in the last column of percentages above: half a winding off or more, by the middle value of the eleven around it on its fibre, with one shift for the whole scroll free. 74 of the fibres stand upright. Those are in the back of their sheet, and where the papyrus is pressed together the back is nearer to the face of the next sheet than to that of its own; so their points are asked four voxels further in. (`bench/anchors.py`, in the table above, asks every point for the nearest line, as scrollturns does, and finds more of them wrong in every program.)

| | points on a wrong wrap | winding 0-12 | 12-30 | 30-54 | 54-70 | of every fibre | fibres with more than half of their points wrong |
|---|---|---|---|---|---|---|---|
| `number --turns` (1.3.0) | 12.0% | 92.6% | 3.8% | 2.4% | 22.7% | 20.5% | 31 of 172 |
| ... and `--joints` | **5.4%** | **4.2%** | 1.5% | 1.9% | 22.4% | **10.8%** | **13** |

**All the programs, asked the same way.** `bench/anchors.py`, with the points of the upright fibres moved those four voxels for everybody; 90% intervals over the fibres:

| points half a winding off or more | with a number | of those | of all points | from winding 12 outwards | each point with the ten around it | the same, from winding 12 outwards | whole turns off, as a rule, in windings 0-7 | 56-63 |
|---|---|---|---|---|---|---|---|---|
| AxWraps 1.4.0, with `--joints` | 96.2% | 11.4% (9.8-13.1) | **14.8%** (12.9-16.8) | 11.5% (9.9-13.4) | **5.4%** (4.0-7.0) | 5.5% (4.0-7.1) | **0** (95%) | 0 (72%) |
| AxWraps 1.3.0 | 96.2% | 17.3% (14.3-20.7) | 20.4% (17.2-24.0) | 12.4% (10.7-14.4) | 12.0% (8.9-15.5) | 6.6% (4.9-8.5) | -1 (94%) | 0 (72%) |
| scrollturns 0.1.0, on its sheets | 92.4% | **10.9%** (8.2-14.1) | 17.7% (14.7-21.2) | **6.1%** (5.1-7.3) | 7.1% (4.4-10.3) | **2.0%** (1.1-3.0) | -1 (65%) | 0 (91%) |
| Forrest's unwrap of 24 December | 91.7% | 48.5% (41.4-55.8) | 52.8% (46.2-59.5) | 46.5% (39.1-53.9) | 47.5% (40.0-55.2) | 45.1% (37.4-53.0) | -1 (85%) | -2 (54%) |
| his unwrap of 29 December | 91.1% | 72.1% (64.9-78.8) | 74.6% (68.1-80.6) | 76.1% (68.8-82.7) | 70.4% (62.5-77.6) | 74.7% (66.8-82.0) | 0 (89%) | -5 (45%) |
| sheetwalk 1.1.0 | 76.8% | 60.7% (54.8-66.8) | 69.8% (65.1-74.5) | 59.2% (52.9-65.7) | 54.1% (47.0-61.5) | 51.7% (44.1-59.5) | -1 (78%) | -3 (50%) |

On the whole AxWraps and scrollturns are level within their margins (scrollturns has 1.7 points of every 100 more wrong, with a margin from 1.3 fewer to 5.3 more). In the core it is AxWraps that is right now. From winding 12 outwards scrollturns is ahead (3.5 fewer, 1.8 to 5.3), and more than a third of what we have wrong there is one corner at the lower end of the scroll, windings 56 to 62, where the papyrus is broken and a sheet is missing under the outer ones: our numbers are one too low in it.

**Its sheets.** `sheets --turns` from that count, the whole scroll: 1,927 cm², and 1,939 before, as the core has a turn less. The same lines, fibres and patches as in the tables below, and 90% intervals of the difference:

| | before (1.3.0) | with `--joints` | difference |
|---|---|---|---|
| points of the 172 fibres within 4 voxels of the sheet of their own turn (`bench/held.py`) | 83.7% | 83.9% | +0.3 (-0.1 to +0.6) |
| the same, of the 51 lines | 92.8% | 92.8% | 0.0 (0.0 to +0.1) |
| points of the 172 fibres on the sheet of a wrong turn, each with the ten around it (`bench/anchors.py`) | 13.6% | **8.5%** | -5.1 (-8.3 to -2.5) |
| the team's benchmark (`bench/team332.py`): the 51 lines within 1/4 winding | 79.5% | 79.6% | 0.0 (-0.1 to +0.1) |
| its held-out patches, area on one winding | **81.0%** | 80.2% | -0.7 (-1.5 to -0.1) |
| its held-out fibres, points on a wrong winding, mean of the fibres | 15.4% | 11.8% | -3.6 (-11.7 to +0.8) |
| ... of all their points | 12.5% | 8.8% | -3.7 (-11.4 to +0.6) |

So the sheets stay where they were and more of them carry the right number. The patches lose a little: that is real, and why is not known.

**How it was made.** The rule was worked out on this joint, looking at the fibres of the core. Eleven forms of it were tried (a quarter or a third of the usual back instead of half; the papyrus at the line or at each depth as the measure; with and without completing a turn). Nine of them leave between 2 and 8 of every 100 points in windings 0 to 12 wrong, and the other two 19 and 30; this one, which leaves 4, was not the best of them: it is the plainest, and the one that also got an invented scroll right whatever the settings. What did not do: to tie the two lines to one turn instead of leaving them alone (41 to 75 of every 100 stayed wrong, and other turns were lost); to go by a fixed amount of back instead of comparing with what is around (18); and to ask the whole scroll and not only the core, which did harm at the outer edge, where the papyrus hangs loose (windings 54 to 70: 23% wrong before, 47% after).

**It has to see the fibres, and it can tell when it does not.** In the core of Scroll 1 (PHerc. Paris 4, slices 7000 to 11400 of the published prediction, 42 mm high, the 32 turns shorter than 45 mm) the rule does harm. People counted 576 steps from sheet to sheet there; without it 557 of them come out the same, and with it 544: it takes out one turn that is there, some 600 voxels from the axis, so that of any two points of a group that they counted 98.3% (96.9-99.3) are right without it and 59.4% (56.1-64.9) with it. What it sees says so itself: 52 of every 100 places there seem to have no back or no face, and 47 in the usual turn. Joints cannot be so many: one takes up less than a tenth of a sheet. So where in most turns more than a quarter of the places are like that, nothing is changed. In that core this stops it; in PHerc. 332, where it is 7 of 100 in the usual turn, it does not. (The quarter was set with these two scrolls in view.)

**Two more scrolls, with nothing set on them.** In PHerc. 139 and PHerc. 1451 people of the team followed fibres through the core as well. These lines carry no winding numbers; but a fibre stays on its sheet, so with the angle taken off all of it has one number, and a program is right on it where it is within half a winding of the middle value of the line (`bench/fibres.py`; 90% intervals over the lines, the two counts compared line by line).

| | without the rule | with it | difference |
|---|---|---|---|
| PHerc. 1451, slices 3600-8600 (48 mm), 2 cm around the axis: points on 350 lines | 70.4% | 70.7% | +0.3 (-0.4 to +0.9) |
| its 14 lines longer than 60 mm | 75.8% | 76.6% | +0.8 (-0.7 to +2.5) |
| one full turn along a line is one winding, on the 10 lines that go around | 55.9% | 48.7% | -7.0 (-18.4 to 0.0) |
| PHerc. 139, slices 14400-18600 (40 mm), 2 cm around the axis: points on 213 lines, **with the brake taken off** | 76.8% | 74.5% | -2.3 (-4.0 to -0.8) |

In PHerc. 1451, where 8 of 100 places in the usual turn have no back or no face, the rule is not stopped and changes little; what it does on the few lines that go all the way around is, if anything, for the worse. In PHerc. 139 half of all places look like that, and the program stops by itself, rightly. So the rule has put one core right, leaves two alone, and is of no use in a fourth. That is why it has to be asked for.

**And it needs the height of a scroll.** In a slab of Scroll 1 a thousand slices high, one centimetre, a gap between two fibres looks like a joint, and the rule took turns out of the core there, too. So below 25 mm nothing is changed, and the other numbers on this page, which are of such slabs, stay as they are.

AndreasHad has published [a list of joints](https://huggingface.co/datasets/andreashad/kollema-windings) of five scrolls, from the places where people stopped following a fibre because its sheet ends: 10 to 14 mm wide, on sheets of 17 to 18 cm. This one is in it (number 30 of PHerc. 332). The others of that scroll lie further out, where the marks run over both layers as over one thick sheet, and do not disturb the count.

### With some windings given

`number --known`, without `--joints`, and `bench/known.py`, which says which fibres to give and asks the others.

| | points on a wrong wrap | winding 0-12 | 12-30 | 30-54 | 54-70 | of every fibre | fibres with more than half of their points wrong |
|---|---|---|---|---|---|---|---|
| no marks: all 172 asked | 12.0% | 92.6% | 3.8% | 2.4% | 22.7% | 20.5% | 31 of 172 |
| four fifths given, the others asked: the five parts together | 3.7% | 0.0% | 1.2% | 2.4% | 13.4% | 6.4% | **5 of 172** |
| nine fibres given, 163 asked: before | 11.4% | 91.0% | 4.1% | 2.4% | 21.6% | 20.4% | 29 of 163 |
| ... and after | 3.5% | 0.0% | 1.3% | 2.3% | 12.4% | 7.2% | **6 of 163** |
| all given, and asked again | 0.4% | 0.0% | 0.0% | 0.3% | 1.3% | 1.1% | 1 of 172 |

The five parts are drawn at random (seed 0): each time four fifths of the fibres are given and the others are asked. The nine are the fibres with most points in each ninth of the windings. The weights, ten for a mark and 0.3 for what it says about its wrap, were set on this scroll, looking at the first of the five parts and at the nine fibres. In another scroll this was not measured yet.

What a mark says about the rest of its wrap is what makes a few of them enough. Without it, with the nine fibres the core stays as wrong as it was (90 of every 100 points in windings 0 to 12; 9.9% of all points, and 23 fibres); with four fifths of all the fibres there are marks nearly everywhere, and it makes no difference (3.6%, and 7 fibres).

TurnLinks [did this first](https://github.com/marttibot/turnlinks-data), with our sheets of version 1.2.0 and the same fibres, in five parts as well: 21 of the 172 on a wrong wrap, and 4 afterwards, also with nine fibres. It asks the surfaces and we ask the numbers of the lines, so the two cannot be put side by side.

### The surfaces: how much of a hand-drawn line they hold

`bench/held.py`. The numbers can be right and the sheet that is cut out of them still run beside the papyrus. The rule is the one of scrollturns ("A point held by a surface"), written anew: a point of a line is held if the surface of the line's own turn passes less than
4 voxels (38 um) from it, once the median distance between the two is taken off the whole line. A point without a surface is not held.

| | lines | `sheets --turns` | `sheets` | scrollturns 0.1.0 | VOLUTA | sheetwalk 1.1.0 | Forrest, 24 December | Forrest, 29 December |
|---|---|---|---|---|---|---|---|---|
| PHerc. Paris 4, slices 13360-14416, the team's evaluation fibres, *nothing was chosen on them* | 313 | 85.0% (83.6-86.4) | 84.3% (82.9-85.6) | 67.4% (64.8-69.9) | 64.1% (61.0-67.1) | 62.3% (60.4-64.1) | | |
| the same, at 6 voxels instead of 4 | | 89.9% | 89.7% | 73.6% | 71.4% | 75.7% | | |
| PHerc. 332, whole, the 51 lines | 51 | 92.7% (92.2-93.2) | 91.7% (91.2-92.2) | 88.8% (88.1-89.5) | 85.2% | 68.5% | 80.9% (79.9-81.9) | 85.0% (84.1-85.9) |
| PHerc. 332, whole, the 172 fibres of the anchors | 172 | 83.8% (81.7-85.7) | 83.4% (81.4-85.3) | 82.9% (80.9-84.7) | | | 73.5% (70.8-76.2) | 66.7% (63.9-69.4) |
| PHerc. 332, whole, the 22 fibres that the team holds out, *read four times, see below* | 22 | 87.0% (82.1-90.8) | 86.0% (81.1-89.9) | 84.9% (80.3-88.8) | | | 78.3% (71.8-84.0) | 66.6% (60.7-72.5) |
| the same, at 6 voxels instead of 4 | | 92.1% | 91.5% | 90.1% (86.7-93.2) | | | 83.8% | 77.6% |

The column `sheets --turns` is version 1.2.1; the column `sheets`, 1.2.0 without asking the network. In PHerc. Paris 4 our surfaces are what `unroll` writes for slices 13328-14448, and both columns are the same count; in PHerc. 332 the first one is what a single `unroll` of the whole scroll leaves, and the other an earlier count, see [below](#how-to-repeat-them). The sheets of the others were taken as they are published. sheetwalk's and VOLUTA's have no winding at every point: it was worked out from the number in their names and the angle.
At other heights of PHerc. Paris 4 this was not measured, and the whole of our sheets there does not exist: the other three publish the entire scroll. In PHerc. 332, VOLUTA's and sheetwalk's numbers are the ones that scrollturns published, by the same rule; the others were measured here.
Forrest calls the unwrap of 29 December preliminary. It has 57 turns where that of 24 December has 65, and its notes leave open which count is right: the anchors, which go up to winding 64.5, say 65. It comes as strips of many turns; they were cut into single turns for this, by the angle around his centre line.

How `sheets` fills the gaps, and how fine it writes, was chosen on slices 1400-4608 of PHerc. 332 with these same lines and fibres, so the rows with the 51 lines and with the 172 fibres are not blind; the one with the 22 fibres is. Step by step there, percent of the points held within 2, 4 and 6 voxels:

| slices 1400-4608 of PHerc. 332 | the 51 lines: 2 | 4 | 6 | the fibres of the anchors: 2 | 4 | 6 |
|---|---|---|---|---|---|---|
| gaps filled in the shape of the wraps beside them | 63.5 | 88.7 | 94.9 | 62.2 | 81.5 | 88.5 |
| they follow the direction of the layers | 64.0 | 89.3 | 95.4 | 62.6 | 82.7 | 89.2 |
| they take the lines that pass by | 64.1 | 89.3 | 95.4 | 63.2 | 82.9 | 89.3 |
| a point every 5 voxels instead of 10, read from the table and not smoothed | 68.4 | 90.6 | 95.7 | 67.4 | 83.9 | 89.6 |
| scrollturns, there | 65.9 | 88.8 | 93.3 | 68.0 | 84.2 | 89.4 |

What is left in the gaps is torn papyrus, and there two more steps help. How they do it was chosen on slices 5000-6500 of the scroll, looking at the fibres of the anchors there, and then asked on slices 2400-3900, where nothing was chosen: 82.5% of the points within 4 voxels
without them, 83.4% when the sheets are drawn to the scraps of their lines, and 85.1% when the network is asked as well (scrollturns 84.0%). The whole scroll, with the sheets as they are written:

| PHerc. 332, whole | the 51 lines: 2 | 4 | 6 | the 172 fibres of the anchors: 2 | 4 | 6 |
|---|---|---|---|---|---|---|
| gaps filled along the layers, with the lines that pass by | 68.4 | 90.6 | 95.7 | 65.1 | 81.6 | 88.0 |
| and drawn to the scraps of their lines: `sheets` | 70.2 | 91.7 | 96.3 | 67.7 | 83.4 | 89.0 |
| and to where the network has them: `sheets --turns`, as 1.2.0 left it | 71.5 | 92.7 | 96.8 | 69.8 | 85.2 | 90.2 |
| *another count, all of it with one `unroll`:* `sheets --turns` of 1.2.0 | 67.5 | 91.5 | 96.3 | 68.9 | 83.8 | 89.0 |
| ... and of 1.2.1 | 71.5 | 92.7 | 96.7 | 69.0 | 83.8 | 89.0 |
| scrollturns | 65.9 | 88.8 | 93.3 | 66.7 | 82.9 | 88.3 |

The 22 fibres that the team holds out had been read once, with the sheets of the first row: 84.1% within 4 voxels and 90.7% within 6. They were read a second time, once more at the very end, with the sheets of the other two rows; nothing was chosen on them either time. A third time they were read for the table of the team, and a fourth time with the sheets of 1.2.1, after it had been decided by the other rows that these would be published.

Does this hold in another scroll? With everything already chosen, on slices 15136-16096 of PHerc. Paris 4, 248 evaluation fibres, one and the same count cut out in several ways:

| within so many voxels | 2 | 4 | 6 |
|---|---|---|---|
| gaps filled in the shape of the wraps beside them | 56.7 | 75.1 | 82.4 |
| along the layers, with the lines that pass by | 60.8 | 77.1 | 83.8 |
| and drawn to the scraps of their lines: `sheets` | 62.9 | 78.2 | 84.1 |
| scrollturns | 56.1 | 74.9 | 81.1 |

What the network adds in this scroll is in the first row of the table above, on slices where nothing was chosen: 84.3% without it, 85.2% with it (in 1.2.0).

The network has most likely learnt from fibres of PHerc. 332 (the settings in its checkpoint name a set `s3_sd2_traced`, and Scroll 3 is PHerc. 332); whether also from PHerc. Paris 4, they do not say. So the rows with `--turns` are no proof for a scroll that it has never seen. The same goes for scrollturns and for Forrest's unwraps, which ask it too.

### The four figures by which the team judges its spiral fits

`bench/team332.py`. The team publishes how it scores its fits of PHerc. 332, and what eleven of them got ([its page](https://dl.ash2txt.org/datasets/spiral_datasets/PHerc0332/20251211183505/README.md)): the points of the 51 lines within a quarter and within half a winding of the median of their line; the area of 597 patches, which the fits
are not given, that lies within 0.45 windings and 57.6 um of one winding; and the points of the 22 fibres, not given either, that lie on a wrong winding. Its program asks the model of a fit, which has a winding everywhere. [TurnLinks](https://github.com/marttibot/turnlinks) worked out how to ask surfaces (`src/eval/benchmark_0332.py`,
MIT): between two of them the winding of a point follows from the distances to both, and a point without a surface counts as wrong. That is written anew here. Asked about the same three unrolls the two programs agree within a point; ours gives 0.3 to 0.9 points more every time, as it takes the edges of the sheets a little wider.

| PHerc. 332, whole | lines: within 1/4 winding | within 1/2 | patches: area on one winding | fibres: points on a wrong winding, mean of the fibres | of all their points |
|---|---|---|---|---|---|
| `unroll` | **79.3%** (78.3-80.3) | **93.7%** (93.1-94.3) | 81.1% (80.0-82.1) | 15.5% (9.7-23.0) | 12.8% (7.1-20.9) |
| 1.2.0, the same count | 77.0% (75.9-78.0) | 92.7% (92.1-93.3) | 81.8% (80.7-82.8) | 15.0% (9.2-22.5) | 12.2% (6.6-20.3) |
| 1.2.0, an earlier count | 79.4% (78.2-80.6) | 93.7% (93.0-94.3) | 81.0% (79.8-82.1) | 14.3% (8.6-21.9) | 12.1% (6.5-20.1) |
| that count, `sheets` without the network | 78.5% (77.4-79.7) | 93.1% (92.4-93.8) | 81.9% (80.9-82.9) | 16.9% (10.5-24.6) | 13.8% (8.0-21.9) |
| the sheets of the third row, moved onto the nearest line of the published prediction, by up to 38 µm | 70.6% (69.6-71.7) | 91.4% (90.7-92.2) | 86.3% (85.3-87.4) | 19.1% (13.1-26.4) | 15.5% (9.8-23.5) |
| scrollturns 0.1.0 | 75.4% (74.1-76.7) | 91.6% (90.9-92.4) | 81.6% (80.4-82.9) | 15.0% (9.3-22.7) | 13.3% (7.3-21.5) |
| Forrest's unwrap of 24 December | 71.5% (70.3-72.7) | 87.0% (86.4-87.7) | 79.2% (77.8-80.5) | 49.5% (35.3-63.6) | 35.5% (21.1-51.9) |
| Forrest's unwrap of 29 December | 73.7% (72.4-74.9) | 91.7% (91.0-92.4) | **86.9%** (85.6-88.0) | 79.8% (67.7-90.7) | 73.5% (57.1-88.8) |
| *the lines moved back onto the papyrus (see below):* `unroll` | 80.5% (79.5-81.4) | 94.0% (93.4-94.6) | | | |
| scrollturns 0.1.0 | 80.6% (79.7-81.5) | 93.2% (92.6-93.7) | | | |
| Forrest's unwrap of 24 December | 76.1% (75.2-77.1) | 88.1% (87.6-88.7) | | | |
| Forrest's unwrap of 29 December | 74.2% (72.8-75.5) | 91.6% (90.7-92.4) | | | |
| *as the team publishes them:* its fit FR20, two seeds | 60.0%, 60.0% | 88.0%, 88.0% | 74.9%, 75.4% | 18.0%, 17.3% | |
| the best of its eleven fits, figure by figure | 60.0% | 88.0% | 75.9% | 17.2% | |
| *as scrollturns publishes it:* its volume with a winding number at every place, not its surfaces | 83.1% | 94.4% | | | |
| *as TurnLinks publishes them, with its own program:* FR20 | 57.9% | 87.0% | 78.9% | 20.6% | 16.8% |
| scrollturns | 74.8% | 91.3% | 80.9% | 15.6% | 13.8% |
| VOLUTA | 75.0% | 92.8% | 82.4% | 53.5% | 37.3% |
| sheetwalk | 56.5% | 81.7% | 88.1% | 61.4% | 46.3% |
| TurnLinks: the surfaces of scrollturns, corrected with 244 fibres that people traced | 75.5% | 93.1% | 82.4% | 11.5% | 9.7% |

The first row against scrollturns, point by point: +3.9 (+3.3 to +4.5) and +2.1 (+1.5 to +2.7) on the lines, -0.5 (-1.2 to +0.2) on the patches, and on the fibres 0.5 more on a wrong winding (from 0.9 fewer to 1.9 more). Against the second row, the same count with the sheets of 1.2.0: +2.4 (+2.2 to +2.6) and +1.0 (+0.8 to +1.2) on the lines; -0.7 (-0.9 to -0.5) on the patches, and on the fibres 0.5 more on a wrong winding (0.0 to 1.0). Most of this is the half voxel by which the sheets have moved. The patches lie on the lines of the published prediction, and of the cells that they lose every second one is 6.1 to 7.5 voxels away from its sheet now, where 6 is the limit and it was 4.6 to 5.9 before.

**The 51 lines lie beside the papyrus.** Junlong Shen [found](https://github.com/protonjls/villa/tree/pherc0332-slice-line-offset), from the scan alone, that every one of them is about 1.9 voxels (18 µm) too far in y and half a voxel in x; the fibres are in their place. The surfaces say the same: those of scrollturns, and ours, fit the lines best when these are moved to that side, and the fibres best when nothing is moved. So the lines were asked once more, moved by what he gives: four rows of the table. AxWraps minus scrollturns is then -0.1 (-0.7 to +0.4) within a quarter of a winding and +0.9 (+0.3 to +1.4) within half of one. All other figures here have the lines as the team publishes them. A shift of two voxels does not matter within half a winding, nor for the count.

The patches were grown by a program on the published surface prediction, and the unrolls that start from it do best on them. 94% of their points lie within 19 µm of the middle of one of its lines, 72% within 10; for the lines that `surface` marks it is 52 and 28%. So the sheets were moved onto the published lines, to see what it does: the fifth row of the table. The patches gain 5.3 points and everything that people drew or followed in the scan itself loses; of the points of the 172 fibres 79.8% are then held within 38 µm of the sheet of their turn, instead of 85.2, and of those of the 51 lines 86.4 instead of 92.7. The sheets that are published have not been moved. Junlong Shen has met the same from the other side: with the patches of the team moved [onto the crests of its winding model](https://github.com/protonjls/villa/tree/pherc0332-flow-resolution/wsm_v3/patch_snap) a spiral fit has more of the lines within a quarter of a winding (60.5 to 64.0%) and a lower score on the held-out patches (76 to 73%). One of the 22 fibres (windings 6.4 to 11.3) lies inside the join in the core, where every program without marks is a turn off (see above): 97.5% of its points are on a wrong winding, 99.4% in scrollturns. Without that one the means are 11.6% and 11.0%.

This was asked on 30 December, the day after the sheets of 1.2.0 were finished, and once more with those of 1.2.1. The patches had never been looked at; the 22 fibres were read for the third time, and nothing was ever chosen on them. The lines are the ones of the tables above, and not blind. And the network that `--turns` asks has most likely learnt from fibres of this scroll, as said above; the fits of the team do not ask it.

### The rule of the other programs, and why our sheets stay where they are

[SpiraFolia](https://github.com/saksham-loonker/SpiraFolia), [DETOUR](https://github.com/let-the-dreamers-rise/detour), sheetwalk and others compare themselves on the 25 surfaces of PHerc. Paris 4 that people have traced and the team has published. A point of them that lies on papyrus is *covered* if a sheet passes
less than 3 voxels (29 µm) from it, and right if that sheet has its number, with one shift free for every surface. The rule was written anew from their description (for slices 15232-16000 it gives sheetwalk 81.5, 97.7 and 79.7%, and SpiraFolia's page says 79.6, 97.9 and 77.9%).
Slices 13456-14320, where nothing was chosen:

| | covered | right, of those | right, of all points |
|---|---|---|---|
| what `unroll` writes | 73.9% | 93.4% | 69.0% |
| the sheets of 1.2.0, moved onto the lines of the published prediction | 81.0% | 93.9% | 76.1% |
| sheetwalk 1.1.0 | 79.5% | 94.5% | 75.1% |
| VOLUTA | 67.3% | 94.4% | 63.6% |
| scrollturns 0.1.0 | 70.2% | 93.8% | 65.8% |

Those surfaces were traced on the published prediction. Its lines pass less than 3 voxels from 85% of their points (slices 15232-16000), and those of `surface`, which marks the sheets with another network, from 74%. So this rule favours sheets that are made from the published prediction, and moving ours onto its lines
(the second row) is enough to cover as much. Is that nearer to the papyrus? The evaluation fibres of the team, which people followed in the scan itself, say no. On slices 15136-16096, where this was tried, the moved sheets hold 48.9% of them within 2 voxels and ours 62.9%, within 4 voxels 75.1% and 78.2%; half-way moves are in between.
On the slices of the table (with 1.2.0): 69.7% and 53.8% within 2 voxels, 85.2% and 81.3% within 4. So they stay where they are.

### Close up: the published prediction, the lines of `surface` and the sheets, along a fibre

A published prediction has no winding numbers, so the rules above cannot be asked of it. `bench/closeup.py` can: at 260 places of slices 13456-14320 of PHerc. Paris 4 one of 55 evaluation fibres can be cut lengthwise for 1.2 mm, in a plane that also holds the direction across the sheet.
There the distance from the fibre to the nearest line is taken every 19 µm, and the median of the place is taken off, since a program may put its sheet at any depth of the papyrus, but should keep to it. How many of the points are left within

| | 10 µm | 19 µm | 29 µm |
|---|---|---|---|
| the published prediction (m7), the middle of what it marks | 39.6% (37.8-41.3) | 63.6% (61.4-65.9) | 77.1% (75.0-79.2) |
| what `surface` marks | 82.0% (79.8-84.1) | 94.7% (93.2-96.0) | 97.1% (95.7-98.1) |
| the sheets that `unroll` writes from it | 69.8% (66.7-72.8) | 88.6% (86.5-90.6) | 94.1% (92.2-95.8) |
| the surfaces of scrollturns | 52.2% (48.4-56.1) | 73.0% (68.6-77.3) | 81.0% (76.9-85.0) |
| the surfaces of VOLUTA | 43.9% (40.4-47.1) | 65.9% (60.5-70.6) | 76.2% (70.0-81.4) |
| the surfaces of sheetwalk | 38.7% (36.8-40.5) | 60.9% (58.2-63.3) | 74.3% (71.6-76.8) |
| the closed windings of TurnLinks | 38.5% (36.8-40.1) | 60.6% (58.5-62.7) | 74.6% (72.4-76.8) |

A point with no line within 86 µm counts as one that is not kept to. At 19 µm the sheets do better than the published prediction at 235 of the places, as well at 10 and worse at 15; against scrollturns it is 162, 70, 28, against VOLUTA 200, 42, 18, against sheetwalk 238, 9, 13 and against TurnLinks 238, 9, 13. Something is lost between the second row and the third: a sheet is drawn through points 48 µm apart and smoothed, and it goes on where nothing was marked. The picture in the README has the first four places in a random order (seed 30), good or bad.
Nothing was chosen on this part of the scroll, and the network of `surface` learnt from patches of ATLAS-15k, not from these fibres.

<a name="broken-corners"></a>
### Broken corners: does a surface stay on its papyrus?

`bench/across.py`. Sheets lie on each other and none goes through its neighbours. A surface that does has left its papyrus, most often to join two ends that are no neighbours, where a corner of the scroll is broken off. So every 20 voxels of a surface the lines that it touches there (of the six nearest patches those less than 3 voxels above or below it) are asked which way they run: along the surface, to within 30 degrees, or across it, by more than 40. Taken over some 40 voxels around, the part of them that runs across says how much the surface is in the way there. It takes no marks of people and no numbers, only the lines, for all programs the ones that `surface` marked. Percent of the surface where more than so many of the lines run across it:

| | more than 10% | 30% | 50% | surface looked at |
|---|---|---|---|---|
| PHerc. 800, slices 11524-12541: **1.2.1** | 3.2 | **0.6** | 0.2 | 1,185 cm² |
| 1.2.0 | 10.1 | 6.0 | 4.4 | 1,297 cm² |
| TurnLinks | 6.0 | 2.0 | 0.9 | 1,050 cm² |
| Forrest's strips of 29 December, six of them | 9.0 | 3.7 | 2.0 | 283 cm² |
| sheetwalk 1.1.0, windings 90 to 129 | 11.8 | 4.2 | 1.8 | 319 cm² |
| PHerc. MANB, slices 8832-9344: **1.2.1** | 2.4 | **0.6** | 0.2 | 220 cm² |
| 1.2.0 | 9.9 | 7.0 | 5.8 | 227 cm² |
| PHerc. 332, whole: **1.2.1** | 5.2 | **0.6** | 0.1 | 1,943 cm² |
| 1.2.0 | 7.9 | 2.2 | 0.8 | 2,018 cm² |

`sheets` cuts by this rule where more than 30% of the lines run across, so what is left of ours says only that the cutting works. Is it right to cut there? In PHerc. 332 people drew lines and fibres. Where less than 6% of what a surface touches runs across it, 94% of the points on the 51 lines lie on the sheet of their turn, and 92% of those on the 172 fibres; between 11 and 17% it is 74 and 78%, and beyond 28% every second one. So little is lost by leaving out what lies beyond 30%: of the points on the lines 0.03%, on the fibres 0.07%. Two other angles, and the maps of the layers instead of the lines, were tried on the same lines and did no better. A sheet ends as well where no line at all is nearer to it than 24 voxels, a quarter of a millimetre: of the points that people drew 0.04% are that far from every line on the 51 lines of PHerc. 332, 0.01% on its 172 fibres, and 0.17% on the 313 fibres of PHerc. Paris 4.

And is the papyrus found again behind the break? Of all patches that have a number, how many lie on the sheet of that number, less than 6 voxels away, how many on the sheet of another number, and how many on none:

| | on its own: 1.2.0 | 1.2.1 | on another: 1.2.0 | 1.2.1 | on none: 1.2.0 | 1.2.1 |
|---|---|---|---|---|---|---|
| PHerc. MANB | 79.1% | 82.3% | 5.8% | 4.1% | 15.2% | 13.7% |
| PHerc. 800 | 84.7% | 83.6% | 7.9% | 6.2% | 7.5% | 10.2% |
| PHerc. Paris 4, slices 13328-14448 | 94.2% | 93.8% | 2.1% | 1.7% | 3.7% | 4.4% |
| PHerc. 332, whole | 91.6% | 91.3% | 2.4% | 2.1% | 6.0% | 6.6% |

In PHerc. MANB more of it is found than before. In the others the cut costs up to a point, the good papyrus beside a break that is left out with the bad, and what lay on the sheet of another number is mostly on none now. This asks nobody but the program itself: it says how much is thrown away, not that the numbers are right.

### PHerc. Paris 4: groups that people counted

`bench/paris4.py`. In every group a person went from one sheet to the next and counted. Two points of a group are right if the number of wraps between them is exactly the one that was counted.

| slices | pairs | 1.2.0 with `surface` and `--turns` | 1.2.0 with `surface` | 1.2.0 | 1.1.0 | sheetwalk 1.1.0 | |
|---|---|---|---|---|---|---|---|
| 13328-14448 | 792 | 100.0% | 100.0% | 100.0% | 99.7% | 99.0% | nothing was chosen on it |
| 15104-16128 | 4,972 | | 93.5% | | 56.0% | 92.4% | opened once with an earlier version (75.2%), and used since; marked by the network of `surface`, without its second look |
| 16896-17408 | 980 | 92.0% (90.7-100) | 84.6% | 92.2% | 41.5% | 95.9% | nothing was chosen on it; sheetwalk leaves 17% of the points without a number. Of the 90 points in 5 groups, 4 are wrong with `surface`, side by side in the group of 44, 2 of them with `--turns` as well, and 8 from the published prediction, 7 of them in a group of 17 |

### Thirteen scrolls: ATLAS-15k

`bench/atlas.py`. [ATLAS-15k](https://huggingface.co/datasets/Qualzz20/ATLAS-15k) has 14,678 patches, each traced on one single sheet. A point is right if it has the number that most points of its patch have. A thousand slices of each scroll, where it
has most patches, chosen before the first result. All counts start from the published prediction: the network of `surface` learnt from these patches. In percent, and in two ways, because they do not say the same:

| scroll | slices | patches | with a number: `--turns` | 1.2.0 | sheetwalk | right, where all have one: `--turns` | 1.2.0 | sheetwalk | right, of all points: `--turns` | 1.2.0 | sheetwalk |
|---|---|---|---|---|---|---|---|---|---|---|---|
| PHerc. 125 | 9728-10752 | 84 | 96.7 | 96.7 | 89.5 | 91.1 | 89.3 | 91.7 | 87.2 | 85.4 | 81.6 |
| PHerc. 139 | 9728-10752 | 195 | 98.6 | 98.6 | 89.5 | 97.3 | 96.5 | 92.3 | 95.7 | 94.8 | 82.4 |
| PHerc. 211 | 8960-9984 | 23 | 97.1 | 97.1 | 91.3 | 94.9 | 92.6 | 88.9 | 91.5 | 88.9 | 80.3 |
| PHerc. 257 | 8704-9728 | 1 | 85.6 | 85.6 | 70.8 | 55.2 | 74.5 | 48.7 | 43.7 | 61.1 | 33.2 |
| PHerc. 343 | 8448-9472 | 2 | 96.7 | 96.7 | 82.4 | 86.0 | 86.2 | 88.2 | 75.1 | 75.6 | 72.0 |
| PHerc. 358 | 6656-7680 | 5 | 98.4 | 98.4 | 91.8 | 97.9 | 95.7 | 96.2 | 96.1 | 93.5 | 88.1 |
| PHerc. 800 | 11520-12544 | 567 | 97.1 | 97.0 | 90.7 | 94.8 | 93.5 | 92.6 | 91.3 | 89.9 | 83.6 |
| PHerc. 813 | 7936-8960 | 62 | 93.9 | 93.9 | 85.4 | 87.8 | 84.6 | 87.3 | 80.9 | 76.9 | 73.9 |
| PHerc. 826 | 7936-8960 | 43 | 96.3 | 96.3 | 87.4 | 86.8 | 81.7 | 87.0 | 81.4 | 76.3 | 75.5 |
| PHerc. 1203 | 8960-9984 | 95 | 96.9 | 96.9 | 90.7 | 95.6 | 93.5 | 94.1 | 92.1 | 90.0 | 84.8 |
| PHerc. 1218 | 11008-12032 | 92 | 95.8 | 95.8 | 85.3 | 89.5 | 89.5 | 84.5 | 84.6 | 84.5 | 71.5 |
| PHerc. 1447 | 11520-12544 | 126 | 98.0 | 98.0 | 94.2 | 95.8 | 95.8 | 94.7 | 93.0 | 93.0 | 88.8 |
| PHerc. 1545 | 9728-10752 | 83 | 93.8 | 93.8 | 85.0 | 80.3 | 78.9 | 83.0 | 73.5 | 71.9 | 69.9 |
| **all** | | 1,378 | **96.9** | **96.8** | **89.7** | **93.3** | **92.0** | **91.3** | **89.5** | **88.0** | **81.5** |

All together, on 710,021 points, with the 90% ranges:

| | 1.2.0 with `--turns` | against 1.2.0 without it | against 1.1.0 | against sheetwalk |
|---|---|---|---|---|
| right, of the points that all of them give a number to | 93.3% (92.8-93.8) | +1.3 (+0.9 to +1.8) | +4.6 (+3.9 to +5.2) | +2.0 (+1.5 to +2.5) |
| right, of all points | 89.5% (88.8-90.1) | +1.4 (+1.0 to +1.9) | +4.6 (+4.0 to +5.2) | +8.0 (+7.3 to +8.7) |
| The 11 others: right, of the points that all of them give a number to | 90.5% (89.6-91.4) | +1.5 (+0.8 to +2.2) | +7.6 (+6.4 to +8.9) | +0.9 (+0.1 to +1.8) |
| The 11 others: right, of all points | 85.6% (84.5-86.8) | +1.6 (+1.0 to +2.3) | +7.4 (+6.2 to +8.7) | +6.7 (+5.6 to +7.7) |

Without `--turns`, sheetwalk and this version are about equally right where both have a number; what differs is how much is left without one, 3% here and 10% there. With it this version is ahead in both ways, on the eleven scrolls where nothing had been looked at with `--turns` before as on all of them. Scroll by scroll: of all points it has more right in every one of the thirteen; where both have a number, in nine, and sheetwalk
in PHerc. 125, 343, 826 and 1545, by 0.2 to 2.7 points. In PHerc. 257, which has a single patch, `--turns` does harm, here and in the next table. PHerc. 814 has patches too, but sheetwalk's surfaces of it are in the coordinates of its other scan, so it was left out here; see *Two scans of one scroll*.

### Far along one sheet: ATLAS-30K

`bench/pairs.py`. A patch is small, so the table above says little about a count that slips half a turn further on. [ATLAS-30K](https://huggingface.co/datasets/Qualzz20/ATLAS-30K) has pairs of patches that lie on one continuous sheet, up to some
centimetres apart: their numbers have to differ by the turns between them (up or down, whichever way each count says that it goes). The same slices as above, starting from the published prediction. Percent of the pairs with the right difference:

| scroll | pairs | continuous sheets | 1.2.0 with `--turns` | 1.2.0 | 1.1.0 | sheetwalk |
|---|---|---|---|---|---|---|
| PHerc. 125 | 63 | 26 | 91.6 | 68.6 | 78.5 | 80.0 |
| PHerc. 139 | 54 | 21 | 93.2 | 72.6 | 72.7 | 98.4 |
| PHerc. 211 | 320 | 84 | 92.5 | 91.9 | 78.7 | 88.7 |
| PHerc. 257 | 8 | 6 | 34.4 | 84.4 | 53.1 | 93.8 |
| PHerc. 343 | 80 | 27 | 85.7 | 83.0 | 75.4 | 67.9 |
| PHerc. 800 | 3,676 | 162 | 74.9 | 64.0 | 68.1 | 69.4 |
| PHerc. 813 | 3 | 1 | 33.3 | 100.0 | 100.0 | 33.3 |
| PHerc. 826 | 4 | 2 | 50.0 | 50.0 | 0.0 | 50.0 |
| PHerc. 1203 | 68 | 30 | 87.7 | 87.7 | 71.2 | 89.0 |
| PHerc. 1218 | 24 | 16 | 90.4 | 96.8 | 87.3 | 90.4 |
| PHerc. 1447 | 285 | 65 | 99.0 | 92.4 | 81.8 | 94.6 |
| PHerc. 1545 | 14 | 3 | 100.0 | 84.2 | 36.8 | 100.0 |
| **all** | 4,599 | 443 | **83.2** | **75.6** | **72.6** | **78.6** |

| | pairs | 1.2.0 with `--turns` | 1.2.0 | 1.1.0 | sheetwalk | `--turns` against sheetwalk | `--turns` against 1.2.0 without it |
|---|---|---|---|---|---|---|---|
| 0 to 5 mm | 1,222 | 88.9 | 87.5 | 81.7 | 85.8 | +3.1 (+0.7 to +5.5) | +1.4 (-1.0 to +3.8) |
| 5 to 10 mm | 1,215 | 88.0 | 80.2 | 73.4 | 80.9 | +7.0 (+3.5 to +10.6) | +7.8 (+4.3 to +11.4) |
| 10 to 20 mm | 1,157 | 77.3 | 61.4 | 61.5 | 71.1 | +6.3 (+0.9 to +11.6) | +15.9 (+9.9 to +22.0) |
| more than 20 mm | 1,005 | 56.6 | 37.8 | 51.9 | 55.1 | +1.5 (-8.7 to +12.5) | +18.8 (+5.8 to +31.9) |
| all | 4,599 | 83.2 | 75.6 | 72.6 | 78.6 | +4.6 (+2.0 to +7.3) | +7.6 (+4.6 to +10.6) |
| all, without PHerc. 139 and 800 | 869 | 91.6 | 88.4 | 77.5 | 87.2 | +4.4 (+1.7 to +7.1) | +3.3 (+0.4 to +6.1) |

One bad spot is enough to lose many pairs: a sheet that goes through it is off by one from there on. In PHerc. 139 all the pairs that go wrong without `--turns` cross the same corner of the scroll, and in PHerc. 800 most of them do: a corner of some 12 mm by 6. The published prediction leaves out one sheet after the
other there, and the lines that are left look like neighbours. That is where the winding surface model helps. It is asked everywhere outside of the core, because the program cannot tell from the prediction where such corners are.

**What was chosen here.** That `--turns` asks where the sheets have room was tried first on these two scrolls: on the bad corner of each, and then everywhere. Asked like on PHerc. 332, about patches several turns apart, it brought the pairs of PHerc. 800 from 67.8% to 72.4%; asked about near ones only, to 74.8% (in PHerc. 139: 75.0%, 86.5%, 87.9%). (Those are from before the last changes; the table has the final counts.) Enlarging
the scan 1.5 times, giving its answers twice the weight, asking twice, and believing a cube less that skips lines were looked at there as well, and made no difference or made it worse. So the rows of PHerc. 139 and 800 are not blind. On the other scrolls it was asked once, with everything decided, and the totals are given for
those alone, too.

### TurnLinks on the same scrolls

[TurnLinks](https://github.com/marttibot/turnlinks) published its closed windings of twelve of these scrolls on 29 and 30 December 2026 (all but PHerc. 343), solved from the same published predictions with the windings of sheetwalk as a witness. They were asked at the same points as in the two tables above: the surface nearest to the point, at most 6 voxels away. PHerc. 139 was asked on its finer scan, the one that TurnLinks and sheetwalk took.

| | AxWraps 1.2.0 with `--turns` | TurnLinks | sheetwalk | AxWraps minus TurnLinks |
|---|---|---|---|---|
| points of 1,376 patches of ATLAS-15k with a number | 96.9% | 96.5% | 89.8% | |
| of those to which all three give one, on the wrap of their patch | 93.6% (93.1-94.1) | 95.1% (94.7-95.6) | 91.5% (91.0-92.0) | -1.6 (-2.0 to -1.1) |
| of all points, on the wrap of their patch | 89.5% (88.8-90.1) | 91.2% (90.5-91.9) | 81.5% (80.7-82.3) | -1.7 (-2.4 to -1.1) |
| 4,449 pairs of ATLAS-30K with the right difference | 82.2% (79.1-85.2) | 83.5% (80.4-86.5) | 78.3% (75.6-80.9) | -1.3 (-4.3 to +1.6) |

So from the published prediction alone it is the better count on the patches. It takes two programs for that; ours gains about as much when it does the same (`join` with sheetwalk's count: 1.8 points on ten scrolls, in [uses.md](uses.md#join)). Where the program starts from the scan, as `unroll` does, it is the other way round: the next table. How the patches of ATLAS-15k would judge that count cannot be asked, because `surface` learnt from them.
The strips that Forrest McDonald has published of all these scrolls came out in the same days, most of them on the new reconstructions of 23 December. They are not in these tables.

### Starting from the scan

`bench/pairs.py --apart`. With a graphics card `unroll` does not start from the published prediction: it marks the sheets again (`surface`), and asks the second network on those. The network that marks them learnt from ATLAS-15k, so it is not judged by those patches here. The patches of ATLAS-30K are others, no name is in both, but some lie side by side with them.
So only the pairs count here whose two patches are more than 64 voxels, half a millimetre, away from every point of ATLAS-15k. The same slices as above; percent of the pairs with the right difference, where all have a number:

| scroll | pairs | continuous sheets | 1.3.0 with `surface` and `--turns` | 1.2.0 with `surface` and `--turns` | with `--turns` | 1.2.0 | 1.1.0 | sheetwalk | TurnLinks |
|---|---|---|---|---|---|---|---|---|---|
| PHerc. 211 | 313 | 81 | 99.1 | 99.1 | 93.9 | 91.6 | 82.2 | 88.7 | 90.3 |
| PHerc. 800 | 498 | 101 | 91.1 | 88.7 | 75.2 | 64.5 | 65.0 | 70.4 | 77.6 |
| PHerc. 1447 | 229 | 58 | 100.0 | 97.9 | 99.4 | 91.0 | 80.8 | 94.8 | 97.0 |
| **all** | 1,040 | 240 | **96.1** | **94.6** | **87.7** | **80.5** | **74.9** | **82.8** | **86.8** |
| 0 to 5 mm | 368 | 170 | 99.4 | 99.1 | 94.4 | 90.0 | 82.0 | 87.6 | 94.6 |
| 5 to 10 mm | 317 | 122 | 97.5 | 96.7 | 90.6 | 86.7 | 78.9 | 87.3 | 91.0 |
| 10 to 20 mm | 166 | 78 | 91.6 | 87.2 | 83.6 | 69.5 | 60.5 | 77.4 | 83.2 |
| more than 20 mm | 189 | 36 | 84.7 | 81.0 | 57.5 | 39.5 | 55.3 | 58.4 | 48.3 |

Together that is 96.1% (94.2-97.8), +8.4 (+5.3 to +11.5) points against the count from the published prediction (1.2.0), +13.3 (+10.2 to +16.5) against sheetwalk and +9.2 (+6.1 to +12.6) against TurnLinks. And 100% of the pairs have a number at both ends, 97% from the published prediction, 94% in sheetwalk. (The network has seen other places of these scrolls, and where `--turns` asks from the published prediction was chosen on PHerc. 800; on a count
that starts from `surface` nothing was chosen there.)

### The same relations, solved to the end

What the patches say about each other is the same in 1.3.0 as in 1.2.1. It is solved to the end now ([method](method.md), step 6), and where the second network is asked with the scan enlarged it is not believed in a cube in which it counts more than 1.3 times the turns of the map of the density of the sheets (step 4). What each of the two does, alone and together, in percent; everything starts from `surface` and asks the second network:

| | 1.2.1 | solved to the end | and with the limit: 1.3.0 |
|---|---|---|---|
| PHerc. 800, slices 11520-12544: 4,322 pairs of ATLAS-30K ᵃ | 92.2 | 93.8 | 94.9 |
| PHerc. 211, slices 8960-9984: 325 pairs ᵃ | 99.2 | 99.2 | 99.2 |
| PHerc. 1447, slices 11520-12544: 285 pairs ᵃ | 98.2 | 100.0 | 100.0 |
| PHerc. 332: points on the 51 lines | 91.4 | 91.2 | 91.5 |
| ... anchors on its 172 fibres | 77.5 | 78.6 | 77.5 |
| PHerc. Paris 4, slices 13328-14448: 792 pairs that people counted | 100.0 | 100.0 | 100.0 |
| PHerc. Paris 4, slices 15104-16128: 5,496 pairs ᵇ | 93.4 | 93.4 | 93.4 |

ᵃ All the pairs in those slices, also those beside what the network of `surface` has learnt from. So these are no blind figures for that network, but its lines are the same in all three columns. ᵇ With the second look of `surface`, as `unroll` does it. Without `--turns` it is 94.2: in this part of the scroll the second network does no good.

**With a published prediction nothing changes: there 1.3.0 counts as 1.2 does.** We tried the new solver there, on a thousand slices of six scrolls. Of the pairs of ATLAS-30K in PHerc. 800 it puts 69.9% right, and the old one 73.9%: 2.0 to 6.1 points less, and that is not chance. In PHerc. 211 they go from 92.6 to 94.3%, in 1218 and 1447 they stay where they were, and in 826 and 1545 there are too few to tell. With the patches of ATLAS-15k no scroll wins or loses more than a point. So the count that breaks the least is the better one where the sheets are marked, and not where whole sheets are missing: around such a place all the relations are wrong in the same way.

**How the limit was chosen.** In the cubes of PHerc. 332 in which the network counts about as many turns as the map has (0.85 to 1.05 times), it is within a tenth of the finished count in 86 of 100; where it counts 1.3 to 1.6 times as many, in 57 of 100, and beyond that in 27, nearly always with too many. Two limits were tried. At 1.15 PHerc. 800 gets to 95.3, but PHerc. 332 loses one of its turns (the anchors fall to 61.5), so it is 1.3. It was chosen on these two scrolls, and the other rows were asked afterwards. With it 13% of the cubes of PHerc. 800 are not believed, 16% in 332, 4% in 211, 17% in 1447 and 18% in Paris 4.

**To the end?** On problems small enough for linear programming, made at random, with up to half of the relations wrong, what the count breaks is within a ten-thousandth of the least there can be (`tests/test_wraps.py`). In PHerc. 800 the numbers of 1.2.1 break 3% more than the new ones, by the same relations.

### How many of the sheets are marked

`bench/marked.py`. A sheet without a line gets no number and cannot be unrolled. How many are there? In four scrolls the program has counted the sheets from the scan itself, with `surface` and `--turns`. Forty cubes of 2.1 mm were picked at random in the papyrus of each, outside of the core, and every step in them from one line to the next was looked up in that count. A step of 0 sheets leads from one layer of a sheet to the other, where the two have come apart; a step of 2 passes over a sheet that has no line. In brackets the middle half of the cubes:

| PHerc. | from sheet to sheet, voxels | the published prediction: sheets marked | steps of 0, 1, 2, 3 or more sheets, % | `surface`: sheets marked | steps of 0, 1, 2, 3 or more sheets, % | a sheet in the map of their density |
|---|---|---|---|---|---|---|
| 211 | 9.3 | 62 (58-69) | 3, 53, 32, 11 | 87 (86-93) | 16, 75, 9, 1 | 1.17 |
| 332 | 11.0 | 74 (69-83) | 4, 69, 22, 5 | 87 (83-92) | 14, 75, 10, 1 | 1.05 |
| 800 | 12.8 | 70 (63-81) | 5, 64, 25, 7 | 90 (87-98) | 20, 73, 7, 1 | 1.14 |
| 1447 | 12.1 | 72 (67-84) | 4, 67, 23, 5 | 88 (86-95) | 18, 74, 7, 1 | 1.08 |

Is that right? In slices 1792-4608 of PHerc. 332 people's lines tell which sheet is which, and by them the published prediction marks 81 of every 100 sheets and `surface` 93. (From one line of the published prediction to the next it is the same sheet in 4% of the steps, the next one in 72%, the second in 20% and a later one in 4%; with `surface` 15, 76, 9 and 1%. From a line that the published prediction has to one that only `surface` has it is the same sheet in 20%, the next one in 67% and a later one in 12%: four of five of the lines that it adds are another sheet.) In the other three nobody has drawn such lines, and the table is worth what our count is worth: the next section is about that. In two parts of PHerc. Paris 4 where the sheets lie loose, 247 sheets that people counted one by one, the published prediction has 102 lines for every 100 sheets and `surface` 111. So where the sheets are easy to tell apart nothing is missing in the published prediction, and one of ten sheets of `surface` is two lines; `number` gives both of them the number of their sheet.

**Why not by the map of their density?** The team publishes one for most scrolls (Lasagna, `grad_mag`), and `number` compares its lines with it and warns when it finds fewer than 80 for every 100 sheets of the map. Where people have counted the sheets one of them is 1.09 in it (PHerc. 332 and Paris 4; in 139 and 1667 0.94 and 0.81). But where they are pressed together it shows more than there are. [sheetstack](https://github.com/brilliantnodes/sheetstack/blob/main/docs/tests.md#how-many-windings-does-the-density-map-show) found that, on nineteen scrolls, going by the windings of KOLLEMA. By our count a sheet is 1.05 of the map in PHerc. 332, 1.08 in 1447, 1.14 in 800 and 1.17 in 211. So by the map even more sheets seem to be missing: in ten cubes of each of thirteen scrolls (`--by-density`) it would be 59 of every 100 that the published prediction marks, in the middle one of them, and 86 that `surface` does. That is not how many there are, but it shows in which scrolls the most are missing:

| PHerc. | from sheet to sheet, voxels | sheets marked in the published prediction | by `surface` | lines for every 100 sheets, one and the other |
|---|---|---|---|---|
| 125 | 9.2 | 58 (53-63) | 86 (83-89) | 59, 97 |
| 211 | 7.7 | 51 (47-67) | 82 (78-90) | 51, 88 |
| 257 | 9.9 | 56 (53-57) | 84 (80-88) | 58, 103 |
| 332 | 13.0 | 86 (86-90) | 93 (91-94) | 90, 113 |
| 343 | 11.2 | 64 (62-69) | 83 (82-86) | 66, 100 |
| 358 | 9.5 | 59 (51-75) | 88 (85-98) | 61, 101 |
| 800 | 11.6 | 69 (61-79) | 91 (90-93) | 70, 106 |
| 813 | 8.0 | 47 (41-52) | 81 (81-91) | 47, 88 |
| 826 | 10.6 | 64 (59-71) | 89 (88-92) | 65, 102 |
| 1203 | 9.3 | 58 (58-65) | 85 (82-86) | 59, 96 |
| 1218 | 9.1 | 63 (60-69) | 91 (90-93) | 63, 102 |
| 1447 | 10.2 | 69 (63-77) | 90 (87-95) | 70, 102 |
| 1545 | 7.5 | 47 (43-51) | 85 (84-87) | 47, 91 |

### How many turns there are

A sheet that is left out over a long way is a turn less in the count, for whatever starts from that prediction. A sheet that has come apart into its two layers can be a turn too many, for a program that marks both. The patches and the pairs above show neither, because they lie along one sheet. So in the three scrolls whose sheets were counted from the scan and that nobody has marked, points near the core were joined to points near the edge at the same height and angle, by straight ways, and every program was asked how many turns there are between the two. Only the ways where all of them have a number at both ends:

| PHerc. | ways | turns on each of them, `unroll` | for every 100 of those: `number --turns` from the published prediction | sheetwalk | TurnLinks | the map of the density of the sheets, at 1.09 for each |
|---|---|---|---|---|---|---|
| 211 | 401 | 56.4 | 76 | 82 | 76 | 120 |
| 800 | 221 | 73.9 | 86 | 92 | 88 | 117 |
| 1447 | 276 | 59.5 | 89 | 94 | 92 | 109 |

The counts that start from the published prediction have the fewest turns, the map of the density has the most, and ours lies in between. (KOLLEMA, which follows the team's winding model outwards, would have about 94, 107 and 102 turns for every 100 of ours, going by the table of [sheetstack](https://github.com/brilliantnodes/sheetstack/blob/main/docs/tests.md#how-many-windings-does-the-density-map-show).) Which is right? The papyrus can be asked, in two ways.

**By its weight.** `bench/weight.py`. A scan is bright where there is papyrus. At places picked at random a straight way leads across the stack, 90 voxels to each side, and what the scan shows around it (40 voxels square) is added up, less the brightness of air, from the first surface to the last one that all programs have there. Every sheet on the way adds as much as a sheet weighs, and every voxel a little more, because between sheets that are close it is not as dark as in open air. How much both are is learnt at the places where all programs count the same number of sheets, to within 5%; from that follows how many there are at all the others. Sheets counted for every 100 that are there, with 90% intervals over the places, those that the two weights are learnt at as well:

| PHerc. | voxels from the axis | AxWraps | scrollturns 0.1.0 | TurnLinks |
|---|---|---|---|---|
| 332, slices 1900-4500 | 150-600 | 96 (93-98) | 96 (94-99) | |
| | 600-950 | 101 (99-104) | 102 (100-105) | |
| | 950-1400 | 95 (93-98) | 98 (95-100) | |
| | **all** | 98 (96-100) | 99 (97-101) | |
| Paris 4, slices 13450-14350 | 200-1100 | 103 (100-107) | 102 (98-105) | 99 (96-102) |
| | 1100-2100 | **121 (117-125)** | 104 (101-108) | 99 (96-102) |
| 1447, slices 11650-12400 | 300-1100 | 106 (101-112) | | 100 (95-105) |
| | 1100-2000 | 102 (99-106) | | 92 (88-95) |
| | 2000-3500 | 107 (103-111) | | 84 (81-88) |
| | **all** | 105 (102-108) | | 91 (88-94) |
| 800, slices 11650-12400 | 400-1500 | 101 (97-105) | | 96 (92-101) |
| | 1500-2600 | 94 (90-99) | | 79 (75-82) |
| | 2600-3800 | 90 (85-95) | | 74 (70-78) |
| | **all** | 95 (91-99) | | 82 (79-86) |
| 211, slices 9100-9850 | 250-900 | 111 (104-117) | | 89 (84-94) |
| | 900-1500 | 112 (106-119) | | 83 (78-87) |
| | 1500-2400 | 95 (86-102) | | 71 (64-76) |
| | **all** | 105 (99-112) | | 80 (75-85) |

In PHerc. 332 the marks of people confirm both counts, and the three bands come out between 5% too low and 2% too high. So much the weight of a sheet can change from one part of a scroll to another, and no smaller difference means anything. In another part of Paris 4, slices 15200-16050, further than 1,200 voxels from the axis, it finds 104 (101-108) for AxWraps, 97 (94-101) for scrollturns and 93 (90-96) for TurnLinks; by the 172 turns that people counted there (slices 15104-16128) it is 102, 99 and 97. It takes for granted that the programs are right where they agree: if both passed over the same sheets there, more would be missing from both than the table says.

**By its fibres.** `bench/layers.py`. A sheet of papyrus is two layers of strips, glued one on the other: in one the fibres run along the wrap, in the other along the height of the scroll. So on the way outwards through a stack of sheets they lie along the wrap once for every sheet. At 60 places picked at random in the papyrus of each scroll, outside of the core, the stack was laid flat, 260 voxels square (2.5 mm) and some ten sheets deep, and every half voxel deeper the scan was asked which way the fibres run there. Every time that they turn to lie along the wrap is a layer. Every program was asked how many sheets there are from the first layer of a place to the last one, by the numbers of its sheets on both sides, so that a hole in one of them does not count against it. All of them at the same places, for the same layers; places where a program has fewer than three sheets are left out for it. With 90% intervals over the places, and the sheets of 1.2.0 (those of 1.2.1 have 1.03 layers for every sheet in PHerc. 332, 0.99 in Paris 4 and 0.96 in 800):

| PHerc. | the sheets of | places | layers | sheets | layers for every sheet | sheets for every 100 of `unroll` |
|---|---|---|---|---|---|---|
| 332 | `unroll` | 55 | 494 | 494 | 1.00 (0.96-1.04) | 100 |
| 332 | scrollturns 0.1.0 | 53 | 468 | 466 | 1.00 (0.96-1.05) | 100 |
| 332 | Forrest's unwrap of 24 December | 55 | 469 | 438 | 1.07 (1.02-1.11) | 94 |
| 332 | Forrest's unwrap of 29 December | 53 | 460 | 390 | 1.18 (1.13-1.23) | 85 |
| Paris 4 | `unroll` | 57 | 609 | 612 | 0.99 (0.97-1.02) | 100 |
| Paris 4 | scrollturns 0.1.0 | 51 | 525 | 468 | 1.12 (1.08-1.16) | 89 |
| Paris 4 | TurnLinks | 56 | 579 | 505 | 1.15 (1.11-1.18) | 87 |
| Paris 4 | TurnLinks, its best version, which is given the marks of people and four other unrollings | 55 | 577 | 510 | 1.13 (1.10-1.16) | 89 |
| 211 | `unroll` | 54 | 624 | 651 | 0.96 (0.94-0.97) | 100 |
| 211 | TurnLinks | 53 | 583 | 445 | 1.31 (1.27-1.35) | 73 |
| 800 | `unroll` | 53 | 466 | 488 | 0.95 (0.93-0.98) | 100 |
| 800 | TurnLinks | 53 | 422 | 370 | 1.14 (1.10-1.18) | 84 |
| 1447 | `unroll` | 54 | 469 | 462 | 1.02 (1.00-1.04) | 100 |
| 1447 | TurnLinks | 53 | 438 | 371 | 1.18 (1.14-1.22) | 86 |

**What was wrong with this in 1.2.0.** It said here that a right count has one layer for every sheet, that ours has 0.99 of them in Paris 4 and that scrollturns and TurnLinks therefore pass over sheets there. But how many layers are seen depends on how strong a layer has to be to count (`--least`), and that had been set so that PHerc. 332 and Paris 4 came out at one as a whole. In Paris 4 the marks of people that confirm our count lie within 1,100 voxels of the axis, 843 of 876 pairs, and most of the papyrus lies further out. Asked there and here by itself (`--from-axis`, 80 places each):

| PHerc. Paris 4, slices 13328-14448 | AxWraps | scrollturns | TurnLinks |
|---|---|---|---|
| 200-1100 voxels from the axis | 1.09 (1.05-1.14) | 1.14 (1.10-1.19) | 1.15 (1.12-1.20) |
| 1100-2100 voxels | **0.90 (0.87-0.93)** | 1.08 (1.04-1.12) | 1.13 (1.09-1.17) |

So where all three are right there is more than one layer for every sheet, and further out only the other two still have as many. Ours has too many sheets there, as by the weight. Of the 272 turns that people counted beyond 1,200 voxels from the axis in slices 13328-17300 scrollturns has 271 in all and TurnLinks 265; and where scrollturns has 100 turns, between 1,100 and 2,100 voxels from the axis, ours has 116. In the other three scrolls it stays as the table says, near the axis and far from it. PHerc. 211: ours 0.98 and 0.96, TurnLinks 1.31 and 1.27. PHerc. 800: near the axis the two are level, 1.01 and 1.03, as they nearly are by the weight, and further out it is 0.93 and 1.11.

Where do the sheets that are not there come from? At the few places of that part that were looked at one by one in the scan, the sheet too many ran two or three voxels beside another one on a single strip of papyrus, or through the air next to it: sheets that have come apart into their two layers, both of which `surface` marks. Near the axis a count of those slices has the same turns whether it starts from the published prediction or from the lines of `surface`; at the edge those lines add some nine turns, and `--turns` four or five more. That is the price of the sheets that `surface` finds, and the next thing to put right.

How far to trust the layers. They lie where the sheets are: 91% of them in PHerc. 211 are less than an eighth of the way to the next sheet from one of ours, 87% in 1447, 85% in 800, 76% in Paris 4 and 64% in 332; by chance it would be 25%. With `--least` 0.010 and 0.025 instead of 0.015 there are 1.08 and 0.88 for every sheet of ours in PHerc. 332. But all programs move together (1.27 and 1.05 for the unwrap that loses five turns), so they should be compared on one scroll, with one setting, and near the axis and far from it one at a time. The stack is laid flat by our sheets, for everybody, because by smoother ones the layers of thin sheets run into each other.

All of this was done on a graphics card of 16 GB. With their memory held to 7 GB, and to 5.3, both networks say the same: `surface` with the second look takes 4.7 GB at the most, and `--turns` 5.4, or 4.3 where there is no room to compile it. Cards from before 2020 do not have bfloat16, which both compute in; there they compute in float16. We had no such card to try it on, but on this one the answers in float16 are nearer to those in full precision than the ones in bfloat16 (on six cubes, at most 0.003 of probability away against 0.019, and 0.01 of a turn against 0.13), and as fast.

### What the fibres say, everywhere

`axwraps fibres`. What lies between every surface and the next one is laid flat in squares of 240 voxels, and at 17 depths, from the one surface to the other, the scan is asked how strongly the fibres run along the wrap there and how strongly upright, in tiles of 60 voxels (half a millimetre). What one sheet looks like on that way is learnt from the surfaces themselves, because most of them are right; for two sheets two steps are taken as one, and for half of one, half a step. What tells them apart is a logistic regression on the shape of that curve, over the tile and those around it (3 mm), and every wrap is judged by what the others have taught. *Surely* means at least twenty times as likely as the other answers.

| our sheets (1.2.1; PHerc. 211: 1.2.0) | surfaces | two against one, told right | half against one | surely called two, of two steps taken as one | surely called half, of half steps | at the same height in their sheet | surely one | surely two | surely half | it cannot tell |
|---|---|---|---|---|---|---|---|---|---|---|
| PHerc. 800, slices 11520-12544 | 241 | 99.7% | 96.5% | 87% | 47% | 74% | 77.5% | 0.2% | 2.3% | 20.0% |
| PHerc. 211, slices 8960-9984 | 107 | 99.9% | 98.4% | 91% | 66% | 81% | 87.0% | 0.2% | 2.0% | 10.8% |
| PHerc. 332, slices 1800-4500 | 123 | 98.8% | 92.8% | 81% | 23% | 68% | 61.6% | 0.5% | 1.9% | 36.0% |

*Told right* is how often, of a step and two steps taken as one, the program says of the right one that it is more like two; by chance that would be 50%. *At the same height*: a surface should follow the written face of its sheet. Then the fibres are at the same point of their turn from lying to upright at all its places; counted are the places less than an eighth of a sheet from the usual one, by chance a quarter. Below 97% and 60% the program says nothing about the surfaces, because then it is they that cannot be read and not the papyrus. That happens with our own in the outer half of PHerc. Paris 4, and in PHerc. 139 when they come from `--quick`, which puts them on the published prediction; with all of PHerc. 332 at once, by a hair (96.9%), where the slices in the table are good enough; and with those of other programs that we tried.

It was made on PHerc. 800 and 211, so those rows are not blind. Nobody has marked where a sheet was passed over, so there is no other proof of it than this one, and a person who looks at the places: that is why they are written as points for VC3D. It tells nothing about a count that is one off over many wraps together, where every step still is one sheet.

### Where it does not help

`--turns` from the published prediction, in the two scrolls whose sheets are pressed together. PHerc. 332, slices 1792-4608: 84.6% of the points of the 51 lines on their wrap, and 84.1% without it. PHerc. Paris 4, slices 15104-16128: 92.1% of the 5,010 pairs that people
counted, and 94.0% without it. The published prediction leaves out many sheets there, so most of the lines seem to have room, the scan is not enlarged for them, and seen like that the network misses sheets, too. That is why a cube where it counts less than 0.85 of the turns that the published map of the density of the
sheets has is not believed: without that rule it was 82.6% in PHerc. 332. (Chosen on these two regions and on PHerc. 800, where it makes no difference: 74.4% of the pairs, 74.5% without the rule.) `surface` finds those sheets. It is what `unroll` starts with on a graphics card of 8 GB or more, and what the rows *with `surface` and `--turns`* are about. Without one `unroll` starts from the published prediction and asks no network.

### Two scans of one scroll

sheetwalk counted PHerc. 139 and 814 on their scans of 2.4 µm. In the tables above all counts of this program are made on the common ones of 9.4 µm, as in the versions before. Now the program takes the finer one by itself, at the level where a voxel is 9.6 µm. The patches and the pairs are the same as above, brought from one scan
to the other with the transform that the team has published; slices 8704-9984 of the finer scan of PHerc. 139, 8448-9728 of that of PHerc. 814. Percent, 1.2.0 without `--turns`, only what lies in both scans:

| | on the common scan | on the finer one | sheetwalk |
|---|---|---|---|
| PHerc. 139, 54 pairs of ATLAS-30K | 74.3 | 88.9 (78.6-97.3) | 98.3 |
| PHerc. 139, points of 195 ATLAS-15k patches, where all have a number | 94.9 | 96.5 | 92.6 |
| ... all points | 93.2 | 93.9 | 82.4 |
| PHerc. 814, points of 51 patches, where all have a number | 81.7 | 82.3 | 81.8 |
| ... all points | 76.1 | 75.8 | 53.3 |

With `--turns` as well, on the finer scan, all of the 54 pairs are right, 96.6% of the points where all have a number and 94.0% of all points. So a part of what sheetwalk was ahead in the pairs of PHerc. 139 was the scan.

### PHerc. 1447: hand-traced sheets

Three sheets of about one wrap each, w058, w060 and w062, traced by hand by Youssef Nader; one point every 40 voxels between the slices 11264 and 14336. A point is right if it is on the wrap
where most points of its sheet are. Only the points that all of them give a number to, 35,546; percent, with the 90% interval over the pieces of the sheets:

| | w058 | w060 | w062 | the three |
|---|---|---|---|---|
| 1.2.0 with `surface --close 0` | 67.7 | 70.4 | 50.1 | 62.4 (60.2-64.5) |
| 1.1.0 | 62.8 | 67.0 | 56.3 | 62.0 (59.7-64.1) |
| sheetwalk | 65.1 | 70.9 | 51.3 | 62.2 (60.0-64.4) |

No difference between them, and most of what is missing is not the numbering's: these sheets themselves move to a neighbour here and there. This version and sheetwalk were made in different ways, and they give the same wrap to
83% of the points; where this version says that a sheet has left its wrap (38% of the points), sheetwalk says so too in 88% of them.

### Fibres followed by hand

`bench/fibres.py`, with the fibres that the annotators of the team followed. A fibre stays in its sheet, so all its points have one number. A point is right if it lies less than half a wrap from the median of its fibre. Percent, in the order 1.2.0 / 1.1.0 / sheetwalk:

| | fibres | points with a number | right, of those | right, of all points |
|---|---|---|---|---|
| PHerc. 139, slices 4608-5632 | 222 | 86.2 / 86.2 / 79.4 | 66.5 / 66.7 / 67.4 | 57.3 / 57.5 / 53.5 |
| PHerc. 332 | 154 | 88.1 / 88.1 / 78.1 | 72.2 / 69.1 / 68.2 | 63.6 / 60.9 / 53.3 |
| PHerc. 1451, slices 6912-7936, *nothing was chosen on it* | 127 | 88.5 / 88.4 / 74.5 | 67.9 / 62.4 / 63.9 | 60.2 / 55.2 / 47.7 |

In PHerc. 1451 this version is ahead of 1.1.0 by 5.5 points (4.0 to 7.2) and, where both have a number, of sheetwalk by 1.6 (-1.2 to +4.6). In PHerc. 139 the three are the same. These percentages are low for everybody: many fibres run along the scroll for some
millimetres where the sheets are pressed together, and it is not known how many of them stay on one sheet.

With `--turns`, on the whole of PHerc. 332, 75.7% (73.1-77.9) of the points with a number are right, against 71.7% (68.9-74.1) without it.

sheetwalk publishes 87.1% for the fibres of PHerc. 332. That is another question (is a full turn along a fibre one wrap?), and it reads its own numbers in its own way. Asked here, in the same way to all, it is 57.4% for this version, 51.5% for 1.1.0 and 46.5% for sheetwalk.

## What was used to develop the program

A number is only a test where nothing was chosen by looking at it. So this is what was looked at.

| what | where |
|---|---|
| the tables that turn a relation into a weight (`solve.py`) were learnt | PHerc. Paris 4, slices 8192-9216; PHerc. 139, slices 4608-5632, wraps 23 to 38 and 47 to 59 |
| things were tried out, and kept if they helped | that `--turns` asks where there is room: the ATLAS patches and pairs of PHerc. 139 and 800, slices 9728-10752 and 11520-12544. Everything else: PHerc. Paris 4, slices 8192-11264, and 15104-16128 after they had been opened once; PHerc. 332, the 51 lines (the second look of `surface` and how fine `sheets` writes were chosen on them) and the 172 fibres; PHerc. 1447, slices 11264-14336; PHerc. 139, slices 4608-5632 |
| kept for the end, and nothing chosen on it | PHerc. Paris 4, slices 16896-17408, opened with the finished version on 28 December; slices 13328-14448 and the fibres of PHerc. 1451, opened on 27 December. (Those fibres had been asked once before, that same morning, about two ways of walking along the layers that were then given up; what came instead was chosen elsewhere.) After that day the program still changed a little, by what was seen in other places, so these two were asked again with the finished version, and the tables have the last answer. The first ones were 100.0% of the pairs, 70.1% of the points on the fibres of the team, and 67.4% on those of PHerc. 1451 |
| looked at after each version, and nothing chosen on it but the weight of `join` (on PHerc. 1218 and 1545) | the ATLAS-15k patches and the ATLAS-30K pairs of the other scrolls |

The area of the hand-traced surfaces of PHerc. 139 on one wrap (86%) is not a test of the numbers: some of the tables were learnt on the same surfaces. It is there because of what it says about w040 to w046, which two checks without
any numbers confirm.

## How to repeat them

Two runs are not exactly alike when a graphics card does the solving, because it does not add up in the same order every time. In PHerc. 1218, one of the most crushed of the thirteen, 2% of the patches got another number the second time: 89.6% and then 88.8% of the points of its ATLAS-15k patches were
on their wrap with `--turns`, 89.5% both times without it, and the same pairs of ATLAS-30K came out right. All of PHerc. 332 was counted twice as well: step by step for 1.2.0, and at the end with the one command. 94% of the patches have the same number in both, and most of the others are one turn off, by the outer edge. With the sheets of 1.2.0 that is 92.7 and 91.5% of the points on the 51 lines, 85.2 and 83.8% on the 172 fibres. The tables have the one command now, because that is what everybody gets.

```sh
axwraps unroll PHerc0332 pherc332/                         # all of the scroll: surface.zarr, wraps.npz, sheets/
python bench/fibres.py pherc332/wraps.npz LINES --sheetwalk PHerc0332 --surfaces scrollturns=pherc332_surfaces/surfaces*0.25
python bench/anchors.py pherc332/wraps.npz anchors_train_records.json --surfaces ours=pherc332/sheets*0.25 scrollturns=pherc332_surfaces/surfaces*0.25
python bench/held.py pherc332/wraps.npz LINES anchors_train_records.json --surfaces ours=pherc332/sheets*0.25 scrollturns=pherc332_surfaces/surfaces*0.25

axwraps unroll PHercParis4 paris4/ --z 13328 14448
python bench/paris4.py paris4/wraps.npz ANNOTATIONS --sheetwalk PHercParis4 --z 13328 14448
python bench/held.py paris4/wraps.npz EVAL_FIBERS --z 13360 14416 --every 6 --surfaces ours=paris4/sheets*0.25 scrollturns=scroll1_surfaces/surfaces*0.25
python bench/across.py paris4/wraps.npz AxWraps=paris4/sheets scrollturns=scroll1_surfaces/surfaces*0.25
python bench/weight.py paris4/wraps.npz AxWraps=paris4/sheets scrollturns=scroll1_surfaces/surfaces*0.25 --bands 200 1100 1100 2100 --places 200
python bench/layers.py paris4/wraps.npz AxWraps=paris4/sheets scrollturns=scroll1_surfaces/surfaces*0.25 --from-axis 1100 2100 --places 80
python bench/closeup.py EVAL_FIBERS --z 13456 14320 --maps published=PREDICTION marked=paris4/surface.zarr/0 --surfaces scrollturns=scroll1_surfaces/surfaces*0.25 AxWraps=paris4/sheets

axwraps number --scroll PHerc0813 --z 7936 8960 --turns turns.npz -o 0813.npz     # from the published prediction: ATLAS-15k and ATLAS-30K
python bench/atlas.py ATLAS 0813.npz --sheetwalk PHerc0813
python bench/pairs.py ATLAS30K 0813.npz --sheetwalk PHerc0813

axwraps unroll PHerc0800 pherc800/ --z 11520 12544          # from the scan: only what the network of `surface` has not learnt from
python bench/pairs.py ATLAS30K pherc800/wraps.npz --sheetwalk PHerc0800 --apart ATLAS
```

The counts are those of 1.2.0, which 1.2.1 has not changed. The columns *1.2.0 with `surface`* leave `--turns` out of `number`, and *1.2.0* starts from the published prediction (`number --scroll PHerc0332`). Each script says at its top where the annotations are.
