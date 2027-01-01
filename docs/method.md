# How it works

1. **Patches.** The prediction is cut into cells of 32 voxels. In each cell, every connected piece is a small, nearly flat patch of one
   sheet.
2. **Relations.** Two patches that touch across the face of a cell are on the same sheet. Leaving a patch along its normal, the first line met is the
   next wrap, unless the two lines are layers of one sheet that has come apart, or a sheet is missing between them. How likely each of these is
   depends on how many sheets fit between the two, going by the published density map and averaged over the pairs of patches around, on the distance, on
   the angle between the two, and on the network that drew them (the published one leaves sheets out, above all where they are packed tightly; the newer
   one draws some sheets twice). On the output of `surface`, contacts get a second look, at what is around them. Short tables, learnt by logistic regression where people have traced the sheets by hand, turn that into a weight, or
   into the opposite: "both are one sheet", "at least one is missing here" (`solve.py`). Without a density map the usual distance between the lines around the
   place takes its part.
3. **Along the grain.** Where sheets are pressed together the lines stop, and start again further on. The scan still
   shows which way the layers run there, and the team publishes that for most scrolls: the surface normals of
   [lasagna](https://github.com/ScrollPrize/villa/tree/main/lasagna). From every patch we walk along the layers, to both sides, up and down, and
   look after 48, 96, 144, 192 and 256 voxels which patch we have come to: less than 3 voxels away, with the next sheet at least 7 away. Then the two should
   have the same number. A walk that goes wrong ends on the sheet beside and says that both are one: it always takes a wrap away, so such mistakes do not
   cancel out, and enough of them pull a whole side of the scroll one wrap in. But the walks that start around it seldom go wrong in the same way. So a
   walk counts by how many of them arrive at the same line, and one that is alone does not count. Scans without these maps are numbered without this step.
4. **A second network that counts (`number --turns`).** Where the sheets are some ten voxels apart neighbours touch, and a touch looks like one sheet that goes on. A turn can be lost there all the way around the
   scroll. The team's winding surface model says for every voxel of a cube which turn it is on, starting anywhere. As published it loses turns in such places as well, but not when the scan is enlarged to twice its
   size first: between the 40th and the 48th turn of PHerc. 332 it is right about 86% of the pairs of patches in a cube, 45% without enlarging. Where there is more room it is the other way round. So where the usual way from one line to the next is shorter than 10.5 voxels it is asked with the scan enlarged twice.
   Where that way is longer than 12 voxels it is asked with the scan as it is, if the lines come from a published prediction: those leave out one sheet after the other in some corners, and the lines that are left look like neighbours. The network of `surface` finds most of these sheets. (In PHerc. 1447 97% of the lines of the published prediction are more than 12 voxels from the next one, and 24% of those of
   `surface`.) Counted like that the network loses its way sooner: in PHerc. 139 it is right about three of four pairs of patches that are one turn apart, and about one of two that are four turns apart. But a sheet that the prediction leaves out is missing between two lines that are next to each other, so there it is asked only about patches that are
   near to each other, and not believed at all in a cube where it leaves one line and the next on the same turn, nor in one where it counts less than 0.85 of the turns that the published map of the density of the sheets has between the same lines: where they are pressed together it misses sheets, too, as long as the scan is not enlarged. With the scan enlarged its mistake is the other one: a sheet that has come apart into its two layers looks like two. So there, with the marks of `surface`, a cube is not believed where it counts more than 1.3 times the turns that this map has (one cube of eight in a thousand slices of PHerc. 800, one of six in PHerc. 332).
   It is asked in every second layer of cubes: a turn that is lost is lost all the way around, and has to be paid for in every cube on its way.
   It is not asked in the first 24 turns around the axis, going by numbers that are worked out without it. In the core the sheets have come apart into their two layers in many places, and from close by two layers look like two
   sheets pressed together: asked there as well, it put two turns too many into the first twenty of PHerc. 332.
   What it says becomes one more kind of relation, *so many turns lie between these two*, for patches taken at random in the same cube: it is over several turns that a lost one shows. A cube counts for less when it puts
   on two turns what surely is one sheet, or puts lines that follow each other two turns apart. It is wrong in one cube of ten all the same, and then a piece of some centimetres comes out one turn off with
   everything around it right. Such a piece has to be cut out of sheets that go on, so with this network the surest contacts count eight times as much.
5. **Which way is out.** Not "away from the axis", which is wrong in crushed scrolls, where the sheets of a lobe run along the radius. Two
   things are measured instead. The *depth* of a point is the number of lines that have to be crossed to leave the scroll by the easiest
   straight way: out is where it gets less deep. In the core, where a few lines missing on one side are enough to shift the deepest
   point by ten wraps, the *bend* of the sheets decides: they always curve around the centre, so the normals that point out open like a fan.
   The axis is the place that the sheets around it bend away from. It is chosen in all slices together, and every step from one to the next has its price: a single slice of a folded scroll can take another place of the core for the axis, and `sheets`, which lays the sheets out by the angle around it, would find nothing there that fits together.

   ![Depth in four scrolls: round, squashed, flattened and folded, with the axis found in each](depth.png)

   *Depth (blue, from the outside to the core) and the axis that was found (orange ring), from the surface prediction alone.*
6. **One global problem, solved to the end.** Every relation is a constraint on the difference of two numbers. Many are wrong: sheets that are glued, layers that peel off, holes. The count that breaks the least of them, each by its weight (least absolute violations, over millions of patches at once), lets the wrong ones lose against the many
   paths that go around them. This is what following a surface locally cannot do.

   To find that count is hard, because what is known at one end of a sheet has to reach the other, and a sheet is thousands of patches long. Handed on from patch to patch it does not get there in time, and then a whole stretch of many sheets stays one off, though the right number would break less. So the patches are put together, those that are tied the most
   first, into groups, these into larger ones, and so on, until some hundreds are left that are solved at once; what comes out is handed back down (algebraic multigrid, `levels.py`). Five steps or so are enough, however large the scroll. Then the whole numbers. Between two of them the cost of a relation changes evenly, so the best whole numbers cost no more than
   the best numbers of any kind. Patches that by now are held a whole number of turns apart are put together for good, the groups are solved again, and what is left in the end is rounded, at the place that breaks the least. On small problems, where linear programming can say what the best is, this finds it. It needs no graphics card.

   That is for the marks of `surface`. With a published prediction the count stays that of version 1.2, which stops short of the least on purpose. These predictions leave whole sheets out. Around such a place all the relations are wrong in the same way, and a count that breaks less need not be a better one: in PHerc. 800 it is worse
   ([measured](measurements.md#the-same-relations-solved-to-the-end)).

   The confidence of a patch is the share of its relations that hold. `join` adds the relations of other counts here, with a fifth of the weight of our own (`--weight`), whatever the number of their rays.
7. **Winding direction.** Going once around the axis along a sheet, the count goes up by one, or down by one. The region is solved both
   ways: with the wrong sign every sheet that goes round arrives two wraps off, so many more relations break. The wrong one has to cost at
   least 0.25% more, and 3.5 times the noise of that difference (measured over blocks of 128 voxels). Otherwise the program says that the
   direction is not clear.
8. **Sheets.** In a crushed scroll the direction seen from the axis is a poor ruler: sheets run towards the axis, or fold back and are met
   twice. So the angle is first bent, smoothly, until it stays the same across a stack of sheets and grows evenly along them (linear least
   squares, from the direction of every numbered line). Where a corner of the scroll is broken off, nothing says how far it is from the end of a sheet to where the same sheet goes on behind the break, and the two sides, back to back, can get the same angles. Such places show themselves: one wrap is met twice at one angle, its faces the other
   way round. Each of them is one more equation, that across the break the angle goes on by as much as the two ends are apart, and the angle is solved again. In a crumpled scroll much looks like such a corner that is none. So they are tried one by one, and one is kept only if with it more of the lines come to lie
   where the others of their wrap are at the same angle. With that angle, every wrap is a table of places, height by angle. Lines that turn
   out to be far from the sheet of their number are left out, and the unseen parts are filled in the shape of the wraps next to them. Then all
   wraps are laid in one row, as if the scroll were unrolled, and what is not seen moves until every step follows the direction of the layers
   (linear least squares again; the seen parts stay where they are). A gap is seldom empty. Often there is a line that got no number, or the number of the sheet
   beside. Where a sheet passes right next to such a line it takes it, and the rest is filled once more, twice over. What is left in the gaps then are scraps:
   pieces of a line that are too small, or fit their neighbours too badly, to be taken for the sheet. One of them says little, but many of them that agree say where the sheet
   runs. So at the very end the filled places are drawn to the scraps of their own wrap. Each place goes to the mean of those around it and of the scraps it has; a scrap counts less the farther it is from
   where the places around would have the sheet, and this distance gets shorter from round to round, so that the sheet settles on one line and not halfway between two.
   With `--turns` the network of step 4 is asked here as well, with the scan enlarged one and a half times, in every cube that has a gap. It gives every voxel a number that is whole on the written face of a sheet and one more on that of the
   next, also where the papyrus is torn and the prediction has no line. Which of its numbers is which it does not know; the lines that are seen in the cube tell, the nearer ones more, and as many of them as agree with it, so much is it
   believed there. Then we go inwards and outwards from every place that was filled in, up to 36 voxels, to where its count passes through the number of that wrap: this is one more scrap for the sheet to be drawn to, and the best of
   them. It also finds lines with a wrong number. One that is a turn off for some millimetres hardly shows in anything else, but if the network, believed by the lines around, has no sheet of that number within three voxels of the line,
   and has one further away, the line is let go and its place is filled in with the rest (`passes.py`). No papyrus goes through its neighbours. So at the end every place of a sheet is held against the lines around it, whatever their number: where more than 30% of those that it touches run across it and not along it, or where none is nearer than a quarter of a millimetre, the sheet ends, and it goes on
   where it is back on its own line. Then each sheet is
   flattened as rigidly as possible, and written with a point every five voxels, read from the table and not between points further apart: in a crushed scroll the sheets bend within ten.
9. **The picture.** Each sheet is flat on a grid of its own, and `picture` lays them side by side. First it levels them, all together (least squares, in rounds; what does not fit loses its say): every sheet is turned by a small angle and moved up or down, until the heights of the scan run
   along it as they do along the sheets one to three turns further in and out, at the same place of the turn, and until it begins at the height where the turn before has ended. The heights of the scan alone would not do: a scroll that does not stand straight in it goes up and down once with every turn, but it
   does so in all its sheets alike. This also puts the pieces of a broken turn where they belong. Then every sheet is pushed along the strip. A turn ends where the next one begins, so the last edge of one sheet and the first edge of the next are one and the same line of the papyrus, and that is where they have to meet
   (compared height by height, over all sheets at once). Where a corner is missing, the gap is as wide as the same corner in the nearest sheet that still has it. Nothing is stretched for it, as if the sheets were of stiff paper. So where two edges are not quite parallel a thin white wedge stays open between two turns; the cracks of the papyrus itself come out dark, not white.
   At the very core the axis runs through the sheets, and a piece that is cut out there can be a ribbon askew on its grid: it is left out, and the program says so. Then the scan is read along the strip, two voxels to each side of the sheet, and where it shows only air nothing is painted.
10. **Who is wrong?** When a surface changes number, either the surface or the numbering has moved to the next sheet. A surface that really
   goes from one sheet to the next has to cross the gap between them; when only the numbering is wrong, it never leaves the papyrus.
   `check` follows the surface across the border and reports it.
11. **Is there one sheet from every surface to the next?** The papyrus tells (`fibres`). A sheet of it is two layers of strips, glued one on the other: in one the fibres run along the wrap, in the other along the height of the scroll. So on the way from one surface to the next they lie along the wrap, stand up, and lie along it again, once. Where a sheet was passed over they do so
   twice, and where two surfaces run on one sheet they get only half way. What lies between every surface and the next is laid flat, square by square, and at 17 depths the scan is asked which way the fibres run, in tiles half a millimetre wide. One tile says little; together with those around it, over some 3 mm, it says a lot. What one sheet looks like is another thing in every scroll, so
   nobody says it beforehand. Most of the surfaces are right, and they teach it: two steps taken as one look like a sheet that was passed over, and half a step like one that was counted twice (logistic regression). Every wrap is judged by what others have taught, never by itself, so the program can also say how much of what is wrong it would see.
