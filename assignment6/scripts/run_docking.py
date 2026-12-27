#!/usr/bin/env python3
"""Dock simvastatin into the HMG site of PDB 1DQA (chains A and B)."""

import json
import subprocess
from pathlib import Path

import numpy as np
from Bio.PDB import NeighborSearch, PDBParser, Select
from Bio.PDB.PDBIO import PDBIO
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, inchi, rdMolDescriptors

ROOT = Path(__file__).resolve().parents[1]
STRUCT = ROOT / "structures"
FIG = ROOT / "figures"
RES = ROOT / "results"
VINA = ROOT / "bin" / "vina"
OBABEL = "obabel"
PYMOL = "pymol"

SMILES = (
    "[H][C@]12[C@H](C[C@@H](C)C=C1C=C[C@H](C)[C@@H]2CC"
    "[C@@H]1C[C@@H](O)CC(=O)O1)OC(=O)C(C)(C)CC"
)
PDB_ID = "1DQA"
BOX_SIZE = (26.0, 26.0, 26.0)
EXHAUSTIVENESS = 8
SEED = 42


class ChainSelect(Select):
    def __init__(self, chains):
        self.chains = set(chains)

    def accept_chain(self, chain):
        return chain.id in self.chains

    def accept_residue(self, residue):
        return residue.id[0] == " "


def run(cmd):
    print("+", " ".join(str(c) for c in cmd))
    proc = subprocess.run(cmd, check=True, text=True, capture_output=True)
    if proc.stdout:
        print(proc.stdout)
    if proc.stderr:
        print(proc.stderr)
    return proc


def ligand_from_smiles(smiles, sdf_path, pdb_path):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    params = AllChem.ETKDGv3()
    params.randomSeed = SEED
    if AllChem.EmbedMolecule(mol, params) != 0:
        raise RuntimeError("RDKit could not embed the ligand")
    AllChem.MMFFOptimizeMolecule(mol)
    Chem.MolToMolFile(mol, str(sdf_path))
    Chem.MolToPDBFile(mol, str(pdb_path))
    info = {
        "formula": rdMolDescriptors.CalcMolFormula(Chem.RemoveHs(mol)),
        "mw": round(Descriptors.MolWt(Chem.RemoveHs(mol)), 2),
        "inchikey": inchi.MolToInchiKey(Chem.RemoveHs(mol)),
        "rotatable_bonds": int(rdMolDescriptors.CalcNumRotatableBonds(Chem.RemoveHs(mol))),
        "heavy_atoms": Chem.RemoveHs(mol).GetNumAtoms(),
    }
    return info


def mah_center(structure):
    mah = None
    for residue in structure[0]["A"]:
        if residue.resname == "MAH" and residue.id[1] == 201:
            mah = residue
    if mah is None:
        raise RuntimeError("MAH A 201 was not found")
    coords = np.array([atom.coord for atom in mah.get_atoms()], dtype=float)
    return coords.mean(axis=0)


def prepare_receptor(src_pdb, dst_pdb):
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("1dqa", str(src_pdb))
    center = mah_center(structure)
    io = PDBIO()
    io.set_structure(structure)
    io.save(str(dst_pdb), ChainSelect({"A", "B"}))
    return center


def pdbqt_ligand(sdf_path, pdbqt_path):
    run([
        OBABEL, "-isdf", str(sdf_path), "-opdbqt", "-O", str(pdbqt_path),
        "--partialcharge", "gasteiger",
    ])


def pdbqt_receptor(pdb_path, pdbqt_path):
    run([
        OBABEL, "-ipdb", str(pdb_path), "-opdbqt", "-O", str(pdbqt_path),
        "-xr", "-p", "7.4", "--partialcharge", "gasteiger",
    ])


def dock(receptor, ligand, center, out_pdbqt, log_path):
    cmd = [
        str(VINA),
        "--receptor", str(receptor),
        "--ligand", str(ligand),
        "--center_x", f"{center[0]:.3f}",
        "--center_y", f"{center[1]:.3f}",
        "--center_z", f"{center[2]:.3f}",
        "--size_x", str(BOX_SIZE[0]),
        "--size_y", str(BOX_SIZE[1]),
        "--size_z", str(BOX_SIZE[2]),
        "--exhaustiveness", str(EXHAUSTIVENESS),
        "--num_modes", "9",
        "--seed", str(SEED),
        "--out", str(out_pdbqt),
    ]
    print("+", " ".join(cmd))
    proc = subprocess.run(cmd, check=True, text=True, capture_output=True)
    text = proc.stdout + "\n" + proc.stderr
    log_path.write_text(text)
    print(text)
    return text


def parse_scores(log_text):
    rows = []
    for line in log_text.splitlines():
        parts = line.split()
        if len(parts) == 4 and parts[0].isdigit():
            rows.append({
                "mode": int(parts[0]),
                "affinity_kcal_mol": float(parts[1]),
                "rmsd_lb": float(parts[2]),
                "rmsd_ub": float(parts[3]),
            })
    if not rows:
        raise RuntimeError("Vina did not print a score table")
    return rows


def best_pose_pdb(poses_pdbqt, ligand_pdb):
    """Write model 1 as PDB. Open Babel rejects a sliced Vina PDBQT block."""
    atoms = []
    in_model = False
    for line in poses_pdbqt.read_text().splitlines():
        if line.startswith("MODEL"):
            if in_model:
                break
            in_model = True
            continue
        if in_model and line.startswith("ENDMDL"):
            break
        if in_model and line.startswith("ATOM"):
            atoms.append(line)
    if not atoms:
        raise RuntimeError("No ATOM records in the first Vina model")
    out = ["REMARK best Vina pose, model 1"]
    for serial, line in enumerate(atoms, start=1):
        element = line[77:79].strip() if len(line) >= 78 else ""
        if not element:
            element = line[12:14].strip()[:1]
        out.append(
            f"HETATM{serial:5d} {line[12:16]} SIM A 301    "
            f"{line[30:54]}  1.00  0.00          {element:>2}"
        )
    out.append("END")
    ligand_pdb.write_text("\n".join(out) + "\n")


def complex_pdb(receptor_pdb, ligand_pdb, out_pdb):
    protein = [
        line for line in receptor_pdb.read_text().splitlines()
        if line.startswith(("ATOM", "TER"))
    ]
    ligand = [
        line for line in ligand_pdb.read_text().splitlines()
        if line.startswith(("ATOM", "HETATM"))
    ]
    out_pdb.write_text("\n".join(protein + ["TER"] + ligand + ["END"]) + "\n")


def contacts(receptor_pdb, complex_pdb, cutoff=4.0):
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("complex", str(complex_pdb))
    ligand_atoms = [
        atom for atom in structure.get_atoms()
        if atom.parent.resname == "SIM"
    ]
    protein_atoms = [
        atom for atom in structure.get_atoms()
        if atom.parent.id[0] == " "
    ]
    search = NeighborSearch(protein_atoms)
    hits = {}
    for atom in ligand_atoms:
        for neigh in search.search(atom.coord, cutoff):
            residue = neigh.parent
            key = (residue.parent.id, residue.id[1], residue.resname)
            dist = float(np.linalg.norm(atom.coord - neigh.coord))
            hits[key] = min(dist, hits.get(key, 99.0))
    rows = [
        {"chain": chain, "resi": resi, "resname": name, "min_distance_A": round(dist, 2)}
        for (chain, resi, name), dist in sorted(hits.items(), key=lambda item: item[1])
    ]
    return rows


def write_pml(path, commands):
    path.write_text("\n".join(commands) + "\n")
    run([PYMOL, "-cq", str(path)])


def render(receptor_pdb, ligand_pdb, complex_path, center):
    FIG.mkdir(parents=True, exist_ok=True)
    cx, cy, cz = [float(v) for v in center]
    hx, hy, hz = [s / 2 for s in BOX_SIZE]
    box_py = f"""
from pymol.cgo import BEGIN, COLOR, END, LINES, VERTEX, LINEWIDTH
cx, cy, cz = {cx}, {cy}, {cz}
hx, hy, hz = {hx}, {hy}, {hz}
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
"""
    (RES / "draw_box.py").write_text(box_py)

    common = [
        "bg_color white",
        "set ray_opaque_background, 1",
        "set antialias, 2",
        "set cartoon_fancy_helices, 1",
    ]
    write_pml(RES / "target.pml", common + [
        f"load {receptor_pdb}, rec",
        "hide all",
        "show cartoon, rec",
        "color slate, chain A",
        "color teal, chain B",
        "orient rec",
        "zoom rec, 8",
        f"png {FIG / 'target.png'}, width=1400, height=1000, dpi=140, ray=1",
    ])
    write_pml(RES / "ligand.pml", common + [
        f"load {ligand_pdb}, lig",
        "hide all",
        "show sticks, lig",
        "set stick_radius, 0.18",
        "color atomic, lig",
        "orient lig",
        "zoom lig, 2",
        f"png {FIG / 'ligand.png'}, width=1000, height=800, dpi=140, ray=1",
    ])
    write_pml(RES / "box.pml", common + [
        f"load {receptor_pdb}, rec",
        "hide all",
        "show cartoon, rec",
        "color gray80, rec",
        "set cartoon_transparency, 0.25",
        f"run {RES / 'draw_box.py'}",
        f"pseudoatom site, pos=[{cx},{cy},{cz}]",
        "hide everything, site",
        "zoom box, 4",
        f"png {FIG / 'box.png'}, width=1400, height=1000, dpi=140, ray=1",
    ])
    write_pml(RES / "docking.pml", common + [
        f"load {complex_path}, complex",
        "hide all",
        "show cartoon, polymer",
        "color slate, chain A and polymer",
        "color teal, chain B and polymer",
        "show sticks, resn SIM",
        "color atomic, resn SIM",
        "set stick_radius, 0.18, resn SIM",
        "zoom resn SIM, 14",
        f"png {FIG / 'docking.png'}, width=1400, height=1000, dpi=140, ray=1",
    ])


def main():
    for path in (STRUCT, FIG, RES):
        path.mkdir(parents=True, exist_ok=True)
    src = STRUCT / "1dqa.pdb"
    receptor_pdb = STRUCT / "receptor_prepared.pdb"
    ligand_sdf = STRUCT / "simvastatin.sdf"
    ligand_pdb = STRUCT / "simvastatin.pdb"
    ligand_pdbqt = STRUCT / "simvastatin.pdbqt"
    receptor_pdbqt = STRUCT / "receptor.pdbqt"
    poses = STRUCT / "docking_poses.pdbqt"
    pose_pdb = STRUCT / "docking_best_ligand.pdb"
    complex_path = STRUCT / "docking_complex.pdb"

    lig_info = ligand_from_smiles(SMILES, ligand_sdf, ligand_pdb)
    center = prepare_receptor(src, receptor_pdb)
    pdbqt_ligand(ligand_sdf, ligand_pdbqt)
    pdbqt_receptor(receptor_pdb, receptor_pdbqt)
    log = dock(receptor_pdbqt, ligand_pdbqt, center, poses, RES / "vina.log")
    scores = parse_scores(log)
    best_pose_pdb(poses, pose_pdb)
    complex_pdb(receptor_pdb, pose_pdb, complex_path)
    near = contacts(receptor_pdb, complex_path)

    box = {
        "center": [round(float(v), 3) for v in center],
        "size": list(BOX_SIZE),
        "reference": "centroid of MAH A 201, the HMG-like ligand in 1DQA",
        "chains": ["A", "B"],
        "exhaustiveness": EXHAUSTIVENESS,
        "seed": SEED,
    }
    (RES / "box.json").write_text(json.dumps(box, indent=2) + "\n")
    (RES / "ligand.json").write_text(json.dumps(lig_info, indent=2) + "\n")
    (RES / "scores.json").write_text(json.dumps(scores, indent=2) + "\n")
    (RES / "contacts.json").write_text(json.dumps(near, indent=2) + "\n")
    score_lines = ["mode\taffinity_kcal_mol\trmsd_lb\trmsd_ub"]
    for row in scores:
        score_lines.append(
            f"{row['mode']}\t{row['affinity_kcal_mol']}\t{row['rmsd_lb']}\t{row['rmsd_ub']}"
        )
    (RES / "scores.tsv").write_text("\n".join(score_lines) + "\n")
    contact_lines = ["chain\tresi\tresname\tmin_distance_A"]
    for row in near:
        contact_lines.append(
            f"{row['chain']}\t{row['resi']}\t{row['resname']}\t{row['min_distance_A']}"
        )
    (RES / "contacts.tsv").write_text("\n".join(contact_lines) + "\n")
    render(receptor_pdb, ligand_pdb, complex_path, center)
    print("best", scores[0])
    print("contacts", len(near))


if __name__ == "__main__":
    main()
