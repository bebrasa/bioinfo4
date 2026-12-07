#!/usr/bin/env python3
"""Сводка по двум предсказаниям: pLDDT, вторичная структура по Cα, отклонения после MMLigner."""

import json
import sys
from pathlib import Path

import numpy as np


def parse_pdb(path):
    atoms = []
    with open(path) as handle:
        for line in handle:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            if line[12:16].strip() != "CA":
                continue
            atoms.append(
                {
                    "chain": line[21].strip() or "A",
                    "resseq": int(line[22:26]),
                    "resname": line[17:20].strip(),
                    "b": float(line[60:66]),
                    "xyz": np.array(
                        [float(line[30:38]), float(line[38:46]), float(line[46:54])],
                        dtype=float,
                    ),
                }
            )
    return atoms


def ca_secondary(xyz, helix_lo=5.0, helix_hi=6.5, strand_lo=10.0, strand_hi=13.5):
    """Грубая разметка по расстоянию Cα(i) — Cα(i+4) и Cα(i) — Cα(i+2)."""
    n = len(xyz)
    labels = ["C"] * n
    for i in range(n - 4):
        d4 = np.linalg.norm(xyz[i] - xyz[i + 4])
        if helix_lo <= d4 <= helix_hi:
            for k in range(i, i + 5):
                labels[k] = "H"
    for i in range(n - 2):
        if labels[i] == "H":
            continue
        d2 = np.linalg.norm(xyz[i] - xyz[i + 2])
        if strand_lo <= d2 <= strand_hi:
            labels[i] = "E"
    return labels


def summarize(path):
    atoms = parse_pdb(path)
    if not atoms:
        raise SystemExit(f"Нет атомов Cα в {path}")
    b = np.array([a["b"] for a in atoms], dtype=float)
    xyz = np.stack([a["xyz"] for a in atoms])
    ss = ca_secondary(xyz)
    conf = {
        "very_high_ge_90": int((b >= 90).sum()),
        "confident_70_90": int(((b >= 70) & (b < 90)).sum()),
        "low_50_70": int(((b >= 50) & (b < 70)).sum()),
        "very_low_lt_50": int((b < 50).sum()),
    }
    return {
        "file": str(path),
        "n_ca": len(atoms),
        "chains": sorted(set(a["chain"] for a in atoms)),
        "plddt_mean": round(float(b.mean()), 2),
        "plddt_median": round(float(np.median(b)), 2),
        "plddt_min": round(float(b.min()), 2),
        "plddt_max": round(float(b.max()), 2),
        "plddt_bins": conf,
        "ss_counts": {k: ss.count(k) for k in ("H", "E", "C")},
        "radius_gyration_ca": round(float(np.sqrt(((xyz - xyz.mean(0)) ** 2).sum(1).mean())), 2),
    }


def main():
    if len(sys.argv) < 3:
        raise SystemExit("usage: analyze_structures.py openfold.pdb omegafold.pdb [out.json]")
    summary = {"openfold": summarize(Path(sys.argv[1])), "omegafold": summarize(Path(sys.argv[2]))}
    text = json.dumps(summary, ensure_ascii=False, indent=2)
    if len(sys.argv) > 3:
        Path(sys.argv[3]).write_text(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
