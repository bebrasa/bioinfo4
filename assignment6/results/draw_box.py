
from pymol.cgo import BEGIN, COLOR, END, LINES, VERTEX, LINEWIDTH
cx, cy, cz = -20.706, 5.986, 24.926
hx, hy, hz = 13.0, 13.0, 13.0
c = [
    (cx-hx, cy-hy, cz-hz), (cx+hx, cy-hy, cz-hz), (cx+hx, cy+hy, cz-hz), (cx-hx, cy+hy, cz-hz),
    (cx-hx, cy-hy, cz+hz), (cx+hx, cy-hy, cz+hz), (cx+hx, cy+hy, cz+hz), (cx-hx, cy+hy, cz+hz),
]
edges = [(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)]
obj = [LINEWIDTH, 3.0, BEGIN, LINES, COLOR, 0.85, 0.35, 0.05]
for a, b in edges:
    obj += [VERTEX, *c[a], VERTEX, *c[b]]
obj.append(END)
cmd.load_cgo(obj, "box")
