# pherc0211-sheets

**About 8,700 cm² of traced papyrus from PHerc 0211, up to 2 % of it perhaps twice. For strips measuring about 330 cm² of it a second, separate program of ours gives
the same turn number. For the rest we give a number too, but nobody has confirmed it. 204.9 cm² more careful surfaces are finished and checked piece by piece.**

The strips measure 8,682 cm². They are about 103,000 thin strips, 1 to 3.5 mm tall. They were traced with [HerculeX](https://github.com/adambetka2/herculex), Adam Betka's public
tool. Ours are the run over the whole roll and the turn numbers. **This is not a finished unrolling:** the strips are not joined into sheets.

PHerc 0211 is a rolled-up scroll that nobody has opened. To read it, you first need the shape of each layer, and
which turn of the roll it belongs to. This package is about these two things only. There is nothing about ink here.

![All strips in one cut across the scroll](figures/strips_section.jpg)
*The scroll cut across at height 8,200, with every numbered strip drawn in. Above: by grade. Below: blue where our surfaces give the strip the same turn number;
orange where nobody has confirmed it. The long smooth line round the outside is the wrapping, not papyrus.*

![One turn laid flat](figures/flat_T24.jpg)
*One half of turn T24, 16 mm high, laid flat. It shows the scan on our surface: the fibres of the papyrus run in both
directions. White places were left open by the program. This is one of the clean pieces (`examples/T024_z06829_a`).*

## Read this first

- **This is not a solved numbering of PHerc 0211.**
- **Many strips don't stay on one sheet from end to end.** We laid them against two hand-made sheets. 66 % and 86 % of their points lie within 4 voxels (0.04 mm). But 57 % and 40 % of the area
  belongs to strips that leave the sheet with more than 1 of 10 points.
- **The shape is one thing, the number another.** A strip without a confirmed number is still traced papyrus. How good the shapes are stands under "How good are the strips?".
- The finished surfaces are a separate set, made by our own program. The clean 204.9 cm² are 167 pieces that pass our own five checks. The full output is 489.3 cm². The rest is
  included, but kept apart and marked. All of it is a small part of the scroll.
- **As far as we can tell, the turn numbers of the surfaces hold up to turn T26. From T27 outward they are unknown.** A second program of ours numbered
  the same papyrus in another way.
  Up to T26 it gives the same number on 95 % of the clean ground. From T27 outward it gives the same number on only 3 %; the two
  drift apart by up to nine turns, and we don't know which one is right. Don't rely on those numbers.
- Passing the five checks means that the *shape* looks right. It does not mean that the *turn number* is right.
- **We missed our own goal.** We wanted 80 % of two hand-made sheets to lie within 4 voxels (0.04 mm) of our surfaces. We
  got 65 % and 76 %. Both sheets lie at one place of the roll (T15 to T17). Where they do lie on our surfaces, our number keeps step with
  the sheet's own turns on more than 99 of 100 points.
- The hand-made sheets were not used to make the surfaces. But we did use them to find a mistake in the program, so
  that comparison is not blind.
- The surfaces cover only heights 5,120 to 11,780 (6 of about 18 cm). The outermost turns are missing.

![Cut across the scroll](figures/cross_section.jpg)
*The same height, 8,200, with our finished surfaces drawn in. Blue passes the checks, orange does not. Further out the
lines get patchy: there the program found no safe answer and left the place open. The colours speak of the shape only; the numbers from 27 up
are not reliable.*

## What is in the box

| folder | what | how much |
|---|---|---|
| `data/clean/` (zip) | surfaces that pass all five checks, below height 9,728 | 167 pieces, 204.9 cm² |
| `data/rest/` (zip) | everything else we have, with the reason it was held back | 503 pieces, 284.4 cm² |
| `examples/T024_z06829_a` | one clean piece, to look at right away | 1 piece |
| `data/areas.tsv` | one row for each piece: turn, does the second program agree, heights, cm², the five checks | 670 rows |
| `turn_numbers/strips_AB/`, `strips_A2/`, `strips_C/` (zips) | the traced strips, by grade | 8,682 cm² |
| `turn_numbers/strips.tsv.gz` | one row for each strip: turn number, grade, place, cm², is the number confirmed | 116,255 rows |
| `sheets.py`, `spiral/` | the program | |

The shapes are too big for the project page. They are five files on the [release page](https://github.com/kamenlevi/pherc0211-sheets/releases/tag/data-v1):

| file | what | size | sha256 |
|---|---|---|---|
| `pherc0211-sheets-clean.zip` | the clean surfaces | 146 MB | `210d62035a55ff624974180221c66e0580042b9bd8651f0bff192155f42f3703` |
| `pherc0211-sheets-rest.zip` | the other surfaces | 232 MB | `978739bc4caeed90a690e325292409d970d2502f5a1400035f5ffc16bd7a91aa` |
| `pherc0211-sheets-strips-AB.zip` | strips of grades A and B, 825 cm² | 35 MB | `17f863d9dc30cacb0757e5a6de8ea6db0fbde16610a5bf9c1547d477acc5ac7c` |
| `pherc0211-sheets-strips-A2.zip` | strips of grade A2, 2,790 cm² | 163 MB | `ce4170b40317b8c0ad068896b0cdb9eb9104b42a020e58a4439d1f28aca01d68` |
| `pherc0211-sheets-strips-C.zip` | strips of grade C, 5,067 cm² | 315 MB | `73c7effb7f1e97363447c74c64d1aeb45714caacad4c426b0b1ad58c4e2040a1` |

Unpack them inside this folder; the folders then appear in their places. You can take only the ones you need.

Each surface is a folder with `x.tif`, `y.tif`, `z.tif` and `meta.json` (tifxyz). VC3D opens it as it is, on top of the
public scan 20250821151803. The name tells what it is: `T024_z06829_a` is turn 24, from height 6,829 up, first half turn.

![Trust map](figures/trust_map.png)
*Every piece at its place. Above: is the shape good? Below: does the second program give the same turn number?*

## Run it

```
pip install -r requirements.txt
python sheets.py run --config examples/config.json --z0 8680 --z1 8728 --radius 330 --seed-z 8704 --out out
```

This runs on a small piece in this folder, without a download, in about half a minute. You get `out/surfaces/` (17
turns, for VC3D) and `out/trust.tsv`.

For the real scroll, straight from the public data:

```
python sheets.py run --config configs/PHerc0211.json --z0 8640 --z1 8768 --radius 500 --out out0211 --cache cache
```

This loads about 380 MB; with our connection it took 6 minutes. A second run takes the blocks from `cache`.

For another scroll, copy a file in `configs/` and put in three addresses: the surface map, the centre line and the scan.
The full height needs `--radius 1500` and a copy of the surface map on your disk (14 GB).

**What machine it needs:** any computer with Python 3; no graphics card, one processor core. Memory: 0.7 GB for the example, 1.7 GB for the
small piece of PHerc 1203 below. At full width it takes about 20 seconds of processor time per plane, so the 833 planes of our
range would take about 5 hours. That last number is reckoned from three planes, not measured.

More commands (they need the zips, except `compare`):

```
python sheets.py join data 24 --out T024                 all pieces of one turn as one surface
python sheets.py strips turn_numbers/strips_AB/z06720.npz                         list the strips of one file
python sheets.py strips turn_numbers/strips_AB/z06720.npz --number 5              write one strip for VC3D
python sheets.py strips turn_numbers/strips_C/z06720.npz --all --together         write all strips of the file as one surface
python sheets.py compare SURFACE OTHER [OTHER ...]       how far apart are two surfaces?
```

## How it works

1. **Start.** In one plane where the middle of the roll is open, follow the innermost sheet round and round. That gives a
   few turns with certain numbers. Then walk outward and count the sheets.
2. **Carry on.** Go up and down the scroll, plane by plane (every 8 voxels). A sheet takes its number from three things:
   the plane next to it, ends that face each other across a small hole, and the rule that the next sheet is the next turn.
3. **Check back.** Number every plane a second time from both sides. Keep only what comes out the same.
4. **Lay the surface.** One surface for each turn. Cut it where it jumps to another sheet.
5. **Place it.** Move each point by at most 3 voxels to the inner face of its sheet in the scan.
6. **Score it.** Five numbers for each piece (next part).

## The five checks

| check | what it asks | limit |
|---|---|---|
| crowding | how many points have another turn within 11 voxels? | at most 26.7 % |
| jumps | how many points have a step of more than 8 voxels to the next? | at most 3.8 % |
| on_map | how many points lie on papyrus in the public surface map? | at least 97.1 % |
| double | how many points show two separate layers in depth? | at most 80.8 % |
| peak | how deep is the brightest layer? | at most 3 voxels |

The limits are the worst values in seven places that lie on hand-made sheets; only for `peak` we gave one voxel more (the worst was 2). Seven is few, so many pieces fail by
a hair. Use the numbers in the table, not only the yes or no. One example: turn T16 at heights 6,829 to 8,538, first half,
is one of those seven places and still fails by a hair on crowding. That is because the limits were taken before the last repair of the surfaces
(there it had 26.7 %), and the table after it (27.1 %). In the table, 270 of the 649 checked pieces pass;
103 of those lie from height 9,728 up and are in `rest` (`above_9728`, see "How it was tested").
The turns T2 and T68 have no neighbour on one side and were not checked, nor was one small piece of T36.

## Side by side

![Side by side](figures/side_by_side.jpg)
*Left: ours. Middle: a hand-made sheet. Right: another public automatic set, which has every 20th turn. The two places were
picked by a rule: the point of the hand-made sheet that lies nearest to the other set, at a fixed height.*

How many points lie on papyrus in the public surface map, within 2 voxels, measured on 23 planes from height 5,632 to 11,264
(fewer where a set does not reach):

| surfaces | on the map | same points moved 20 to 40 voxels |
|---|---|---|
| ours, clean (16 planes) | 96.7 % | 44 % |
| ours, the rest (23 planes) | 94.5 % | 45 % |
| hand-made 3305 (19 planes) | 99.1 % | 43 % |
| hand-made crop1711 (7 planes) | 84.3 % | 45 % |
| other public automatic set, every 20th turn (22 planes) | 51.8 % | 42 % |

Please read this fairly. Our surfaces are *made from* this map, so they should score high; the others follow the scan in
other ways. The other automatic set gives whole sheets without holes. Ours leaves out every place that is unclear.

| our surfaces against two hand-made sheets | crop1711 | 3305 |
|---|---|---|
| within 4 voxels of one of our turns (goal: 80 %) | 64.6 % | 75.7 % |
| within 8 voxels | 79.2 % | 78.0 % |
| middle distance | 2.8 voxels | 1.7 voxels |

## The traced strips

HerculeX follows the sheets in slabs of 368 planes. We ran it over the whole roll (version of 30 November 2026, commit 70dbbeb, on the surface map above), cut the strips where
two slabs overlap, so that nothing is counted twice along the height, and gave them turn numbers: a program
collects all signs that two strips are the same turn or neighbours, and finds the numbers that fit best. All areas are measured on the shapes, two triangles a cell.

| where | area |
|---|---|
| up to T26, heights 5,120 to 11,784 (where our surfaces can check) | 536 cm² |
| up to T26, other heights | 583 cm² |
| from T27 outward: turn number unknown | 6,336 cm² |
| below height 4,096: numbers with a zero of their own (`own`) | 1,227 cm² |
| **all** | **8,682 cm²** |

**What "confirmed" means.** About 330 cm² (`confirmed = yes` in the table) are strips in groups that are firmly tied together, and at least 90 % of what the group has on our surfaces up to T26 bears the same
number. About 190 cm² of them lie on such a surface themselves; the rest belongs to the same strips or groups. On about 11 cm² the strip itself lies on a surface with another number (`confirmed = yes`, but `second_count = other`). Strip by strip, up to T26 at all heights: 314 cm² have the same number, 56 cm² another one, 30 cm² are
mixed, and 681 cm² touch no surface or hardly one, so nobody knows. Both programs follow the same public surface map, so a fault in the map could sit in both.

**From turn T27 outward nothing can be claimed.** Our two countings part at one spot: on turn T27, where the flattened roll folds, at angles of about 150 to 180 degrees round the public
centre line. Beside it, at about 195 to 255 degrees and heights 5,120 to 8,538, one more sheet lies between T26 and T27 in many places, and in the scan the layers look torn and shifted there.
We don't know which sheet goes on in which. Whoever wants to number the outer turns should begin at this fold.

### How good are the strips?

How many points lie on papyrus in the public surface map, within 2 voxels, on 12 planes drawn by lot from the whole height:

| grade | on the map |
|---|---|
| A | 96.0 % |
| B | 95.2 % |
| A2 | 92.2 % |
| C | 91.7 % |
| all | 92.2 % (worst plane 89.5 %) |
| the same points moved 20 to 40 voxels | 46.5 % |

The strips are *made from* this map, so they should score high. Against the two hand-made sheets, which were not used to make the strips:

| strips that touch the hand-made sheet | crop1711 | 3305 |
|---|---|---|
| points within 4 voxels | 66 % | 86 % |
| points within 8 voxels | 74 % | 88 % |
| area in strips that leave the sheet with more than 1 of 10 points (beyond 8 voxels) | 57 % | 40 % |
| area in strips that leave it with more than half | 16 % | 6 % |

- **So many strips don't stay on one sheet from end to end.** Nearly all of these are grade A; there is too little of B, A2 and C on the hand-made sheets to judge them.
- No strip runs from one turn of a hand-made sheet to the next turn of the same sheet (0 of 55 on crop1711; the other sheet is too short to tell).
- Another sign, up to T26 on our surfaces: 12 % of the strips of grade A lie on two of our turns (more than 1 of 10 points on a second one), 17 % in B, 18 % in A2, 18 % in C.
- About 3 % of the points have another strip within 3 voxels. There the same sheet may be counted twice; that would be up to 2 % of the area.
- At least 1 % is the wrapping round the scroll, not papyrus.
- We give no share of the whole scroll, because we have no good measure of its full area. Of all lines in the public surface map, the strips follow 27 % (within 4 voxels, same 12 planes).

### How good are the numbers?

| grade | area | same number as our surfaces, up to T26 | of it where we checked more carefully | right there, in pieces |
|---|---|---|---|---|
| A | 602 cm² | 94 % | 306 cm² | 96.4 % (478 of 496) |
| B | 223 cm² | 84 % | 39 cm² | 96.7 % (118 of 122) |
| A2 | 2,790 cm² | 69 % | 145 cm² | 77.3 % (163 of 211) |
| C | 5,067 cm² | 57 % | 199 cm² | 73.3 % (126 of 172) |

- **From T27 outward every grade agrees with our surfaces on 12 % or less.** A good grade does not help there.
- "Right" in the last column means: the same number as our own, more careful numbering. Nobody has an outside answer key. The grades were set on
  the same pieces, so the shares are a little too kind. We checked only `turn` -11 to 24, heights 5,250 to 10,407, grade B only up to 6,911. Of 1,001 checks, 16 lie further out.
- When a number is wrong, a whole strip is wrong, often by one turn, sometimes by several. You can't see it on the strip.
- The table has 116,255 numbered pieces; about 13,000 tiny ones have no shape of their own (0 cm²). Between 4,096 and 5,120 there are no numbers.
- In A2 and C some numbers lie outside -13 to 63 (342 cm²). They can't all be right and are marked `plausible = no`.

### Another public set of the same scroll

[herculaneum-traced-sheets](https://huggingface.co/datasets/ROSSAAT/herculaneum-traced-sheets) by ROSSAAT (CC BY-NC 4.0, 28 December 2026) covers 26 scrolls. On PHerc 0211 it has 3,694 cm², and
206 cleaned pieces of up to 21 cm². Those pieces are much longer than our strips. It has no turn numbers; ours has. If you want long pieces, take theirs. We tried to use them as glue between our strips. It did not
make more of our numbers trustworthy.

### Two countings

The surfaces have a number T, the strips have a number `turn`. Each has its own zero.
So on the same spot, T minus `turn` should always give one and the same number. That is a test of both. The number is 12. How often do the clean
surfaces and the strips of grades A and B pass?

| height | up to T26 | from T27 on | both together |
|---|---|---|---|
| 5,120 to 6,829 | 84 % | 2 % | 62 % |
| 6,829 to 8,538 | 99 % | 3 % | 75 % |
| 8,538 to 9,728 | 99 % | 3 % | 83 % |
| all | 95 % | 3 % | 73 % |

Up to T26, T = `turn` + 12, and the two support each other. Both follow the same public surface map, though, so a fault in the map
could sit in both. From T27 outward at least one of the two is wrong, and we can't say which. The column `second_count` in
`data/areas.tsv` gives the answer piece by piece: `same` (on 80 % of the points or more), `mixed`, `other` (on 20 % or less) or `no strip`. 71 clean
pieces up to T26 are `same`, 107 cm².

(The strips begin a new turn at another angle than the surfaces: at angles below 180° round the centre line it is T = `turn` + 11.)

## A second scroll

PHerc 1203, straight from the public data, only the addresses changed:

```
python sheets.py run --config configs/PHerc1203.json --z0 14984 --z1 15048 --radius 500 --seed-z 15000 --out out1203 --cache cache
```

![PHerc 1203](figures/second_scroll.jpg)
*A trial, not a result: 0.6 mm of height round the centre. The program laid 21 turns; 17 of 42 pieces pass the checks (0.6 of 1.6 cm²).*

The picture shows the faults too. The loose innermost sheets were missed, so the count does not begin at the true centre.
A few short lines have a number that can't belong there, like the 12 next to the hole. In the crowded upper half most pieces fail.
There is no hand-made sheet here to check the numbers against.

## What it does not do

- It needs one height where the middle of the roll is open. In PHerc 0125 and PHerc 0800 we found none: the middle is
  crushed, and the program stops with a message. We tried to start by counting sheets along a line instead. On PHerc 0211
  at most 16 % of the numbers then agreed, so we left that out.
- It does not fill holes. Where the surface map is unclear, the surface stays open.
- It can slip by a turn or more and not notice.
- It says nothing about ink or writing.

## How it was tested

- `python -m unittest discover tests` (14 tests; three of them need the zips and are skipped without. About 15 seconds, with the zips 45). A made roll with known turns, both ways round and with a tear: the count
  must be right on more than 99 % of the points. For the checks, a fault is planted on purpose (off the sheet, jumps, a neighbour too close), and
  the right check must notice it.
- An earlier version of 13 December slipped by a turn on 20 % and 8 % of the two hand-made sheets, and on 34 to 49 % from height 9,728 up.
  That is why nothing from there up is called clean. The surfaces in this package do much better there, but we don't move a line after
  seeing the result.
- This code is a clean rewrite of the programs that made the data. Step by step it gives the same result: the
  start plane (188,499 points), one plane (399,648 points), one full turn, its placing and its checks, all with no difference.
- Most numbers on this page were counted a second time with other programs. These were measured only once, by us, and not counted a second
  time: the 27 % of the map's lines, the 1 % of wrapping, the 0 of 55 strips that change turn on crop1711, this comparison of old and new code, the 16 % of the dropped start, the pieces of PHerc 1203, memory, download and running times.

## Data, licences, credits

- Code: MIT. Data and pictures: CC BY-NC 4.0, like the scans they come from (`LICENSE-DATA.md`).
- Scan, surface map (`surface-m7`, 13 April 2026) and centre lines: [Vesuvius Challenge open data](https://scrollprize.org/data),
  EduceLab and the Vesuvius Challenge team.
- Hand-made sheets `crop1711` and `3305`: Priyank Aranke
  ([repository](https://github.com/priyankaranke/vesuvius-studio-multiscroll-cpt), CC BY-NC 4.0). Not included here.
- The other automatic set: Paulo Camillo ([vesuvius-eligible-meshes](https://github.com/pscamillo/vesuvius-eligible-meshes), MIT).
  Not included here.
- The set named for comparison: ROSSAAT ([herculaneum-traced-sheets](https://huggingface.co/datasets/ROSSAAT/herculaneum-traced-sheets), CC BY-NC 4.0). Not included here.
- Strip tracing: [HerculeX](https://github.com/adambetka2/herculex) by Adam Betka, MIT.
- File format and viewer: VC3D, [ScrollPrize/villa](https://github.com/ScrollPrize/villa).
- Our other projects: [ink-lookalikes](https://github.com/kamenlevi/ink-lookalikes), [herculaneum-lab-notes](https://github.com/kamenlevi/herculaneum-lab-notes).
- An AI (Claude, by Anthropic) wrote most of the code and text, and ran the measurements, under human direction.
