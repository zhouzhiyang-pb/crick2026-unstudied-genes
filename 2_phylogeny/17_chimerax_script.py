#!/usr/bin/env python3
"""
Step 17: generate a ChimeraX command script (.cxc) that shows the GOI structure
coloured by ConSurf conservation (blue = conserved, red = variable), with the
candidate literature / annotation residues highlighted on top.

Colours:
  ConSurf background  blue -> red  (B-factor = ConSurf Rate4Site score)
  annotation          magenta      (known UniProt residue, e.g. the FAD-histidine)
  literature          orange       (from papers, mapped from a homolog)

Usage:
  python3 2_phylogeny/17_chimerax_script.py <gene>

Output:
  <gene>/2_phylogeny/candidate_residues.cxc

Then open it in the ChimeraX GUI (headless --nogui / --offscreen cannot render
images on macOS because OpenGL is unavailable):
  open <gene>/2_phylogeny/candidate_residues.cxc
"""

import argparse
import csv
import os
import sys

# goi.py lives at the repo root, one level above this folder.
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import goi

COLORS = {"annotation": "magenta", "literature": "orange"}

# Absolute paths, so the .cxc works no matter where ChimeraX is launched from.
BASE = os.path.dirname(os.path.abspath(__file__))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("gene", choices=sorted(goi.load_goi()))
    args = ap.parse_args()
    gene = args.gene
    goi_ac = goi.accession(gene)

    # Group literature / annotation residues. Conservation is the ConSurf
    # B-factor background, not a separate highlight.
    by_source = {"annotation": [], "literature": []}
    for r in csv.reader(open(f"{gene}/2_phylogeny/candidate_residues.csv")):
        if r and r[0] != "goi_residue" and r[2] in by_source:
            by_source[r[2]].append(r[0])

    # ConSurf PDB has the Rate4Site conservation score in the B-factor column.
    consurf_pdb = os.path.join(BASE, gene, "2_phylogeny", "concatenated_families_full",
                               "consurf", f"{goi_ac}_With_Conservation_Scores.pdb")
    png = os.path.join(BASE, gene, "2_phylogeny", f"{goi_ac}_candidates.png")

    lines = [f"open {consurf_pdb}"]
    lines.append("color bfactor #1 palette bluered")  # ConSurf conservation
    for source, residues in by_source.items():
        if residues:
            lines.append(f"color :{','.join(residues)} {COLORS[source]}")
    lines.append(f"save {png}")

    out_dir = f"{gene}/2_phylogeny"
    os.makedirs(out_dir, exist_ok=True)
    out = f"{out_dir}/candidate_residues.cxc"
    with open(out, "w") as fh:
        fh.write("\n".join(lines) + "\n")

    print(f"wrote {out}")
    for line in lines:
        print(f"  {line}")


if __name__ == "__main__":
    main()
