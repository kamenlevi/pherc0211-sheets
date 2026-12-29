# The table `areas.tsv`, column by column

| column | meaning |
|---|---|
| area | name of the folder (from the zips) with the surface: turn, first height, half of the turn |
| folder | `clean` (all five checks passed, below height 9,728) or `rest` |
| turn | our turn number T, counted outward from the innermost sheet the program could follow; not the true first turn of the roll |
| turn_number | `usually right` up to T26, `usually right, less tested up here` from height 9,728 up, `unknown from T27 on` |
| second_count | does the second program (the strips) give the same number? `same` on 80 % of the points or more, `other` on 20 % or less, `mixed` between, `no strip` with fewer than 40 points |
| second_share, second_points | the share of points with the same number, and how many points there were |
| z_first, z_last | height range, in voxels of 9.362 µm |
| half | `a` or `b`: first or second half of the turn, round the centre line |
| cm2 | area of the cells with four corners, two triangles a cell; open places don't count |
| open_share | share of the piece that was left open |
| shape_passes | `yes`, `no` or `not checked` |
| held_back_by | why a piece is in `rest`: the checks it failed, `above_9728` or `not checked` |
| points | number of points measured |
| crowding, jumps, on_map, double, peak | the five checks; the limits are in the main README |

Load one surface in Python: `from spiral import tifxyz; G = tifxyz.read("examples/T024_z06829_a")` gives an array of
points (x, y, z) in voxels of the scan; points without a sheet have z = -1.

# The table `turn_numbers/strips.tsv.gz`

| column | meaning |
|---|---|
| unit_z | first plane of the slab; also the name of the file with the shape |
| piece, strand, half | the strip inside the slab (`a`, `b`: half of the turn) |
| grade, turn, zero | grade, turn number, and `main` or `own` zero (T = `turn` + 12, at angles below 180° + 11) |
| plausible | `no`: the number lies outside -13 to 63 |
| height, radius, angle | the middle of the strip, round the centre line |
| cm2 | area of its shape; 0 = no shape of its own |
| on_surface, same_share | cm² of it on one of our surfaces up to T26 (within 4.5 voxels), and the share of that with the same number |
| second_count | `same` (80 % or more), `other` (20 % or less), `mixed`, `no surface` (less than 0.0157 cm² of contact) |
| group | strips with the same group number are firmly tied together |
| confirmed | `yes`: `turn` at most 14, the group has at least 0.0785 cm² on our surfaces up to T26, and 90 % of that has the same number |
