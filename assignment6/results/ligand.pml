bg_color white
set ray_opaque_background, 1
set antialias, 2
set cartoon_fancy_helices, 1
load /Users/nikitakochanov/Desktop/bioinfo4/assignment6/structures/simvastatin.pdb, lig
hide all
show sticks, lig
set stick_radius, 0.18
color atomic, lig
orient lig
zoom lig, 2
png /Users/nikitakochanov/Desktop/bioinfo4/assignment6/figures/ligand.png, width=1000, height=800, dpi=140, ray=1
