bg_color white
set ray_opaque_background, 1
set antialias, 2
set cartoon_fancy_helices, 1
load /Users/nikitakochanov/Desktop/bioinfo4/assignment6/structures/receptor_prepared.pdb, rec
hide all
show cartoon, rec
color gray80, rec
set cartoon_transparency, 0.25
run /Users/nikitakochanov/Desktop/bioinfo4/assignment6/results/draw_box.py
pseudoatom site, pos=[-20.706,5.986,24.926]
hide everything, site
zoom box, 4
png /Users/nikitakochanov/Desktop/bioinfo4/assignment6/figures/box.png, width=1400, height=1000, dpi=140, ray=1
