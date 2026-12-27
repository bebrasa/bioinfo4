bg_color white
set ray_opaque_background, 1
set antialias, 2
set cartoon_fancy_helices, 1
load /Users/nikitakochanov/Desktop/bioinfo4/assignment6/structures/docking_complex.pdb, complex
hide all
show cartoon, polymer
color slate, chain A and polymer
color teal, chain B and polymer
show sticks, resn SIM
color atomic, resn SIM
set stick_radius, 0.18, resn SIM
zoom resn SIM, 14
png /Users/nikitakochanov/Desktop/bioinfo4/assignment6/figures/docking.png, width=1400, height=1000, dpi=140, ray=1
quit
