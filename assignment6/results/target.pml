bg_color white
set ray_opaque_background, 1
set antialias, 2
set cartoon_fancy_helices, 1
load /Users/nikitakochanov/Desktop/bioinfo4/assignment6/structures/receptor_prepared.pdb, rec
hide all
show cartoon, rec
color slate, chain A
color teal, chain B
orient rec
zoom rec, 8
png /Users/nikitakochanov/Desktop/bioinfo4/assignment6/figures/target.png, width=1400, height=1000, dpi=140, ray=1
