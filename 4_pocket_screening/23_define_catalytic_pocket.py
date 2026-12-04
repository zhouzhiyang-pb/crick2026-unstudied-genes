#!/usr/bin/env python3
"""
Step 23: define the active-site pocket as all residues within a radius of the
known catalytic / binding residues (the "literature" + "annotation" sources in
candidate_residues.csv). This is our "ground-truth" pocket, to cross-check the
P2Rank and Fpocket+SBDD pockets.

Usage (from the repo root):
  python3 4_pocket_screening/23_define_catalytic_pocket.py <gene> [--radius 10]

Output:
  <gene>/4_pocket_screening/catalytic_pocket.tsv   (pocket residue numbers)
  <gene>/4_pocket_screening/<goi>_pocket.pdb       (PDB subset, for DrugCLIP)
"""

import argparse
import os
import sys

# goi.py lives at the repo root, one level above this folder.
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import goi

# Core catalytic / binding residues (mapped from the primary characterised
# homolog), used as the pocket centres. Using ALL literature residues is too
# broad: many come from distant homologs' non-catalytic features (e.g. GFOD1's
# pseudoenzyme loop, LigC's signature motif).
CORE_CATALYTIC = {
    "SPBC115.03": [99, 188, 198, 127, 161, 287, 315],  # DHDH triad + substrate pocket
    "SPAPB1A10.12c": [61],                              # covalent FAD-His
}


def read_ca_coords(pdb_path):
    """Return {residue_number: (x, y, z)} for CA atoms of an AlphaFold PDB."""
    coords = {}
    for line in open(pdb_path):
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            resnum = int(line[22:26].strip())
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
            coords[resnum] = (x, y, z)
    return coords


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("gene", choices=sorted(goi.load_goi()))
    ap.add_argument("--radius", type=float, default=10.0)
    args = ap.parse_args()
    gene = args.gene
    goi_ac = goi.accession(gene)

    # Core catalytic / binding residues (see CORE_CATALYTIC above).
    centers = CORE_CATALYTIC[gene]
    print(f"centres ({len(centers)}): {sorted(centers)}")

    coords = read_ca_coords(f"{gene}/alphafold/{goi_ac}.pdb")

    pocket = set()
    for res, (x, y, z) in coords.items():
        for c in centers:
            if c not in coords:
                continue
            cx, cy, cz = coords[c]
            if ((x - cx) ** 2 + (y - cy) ** 2 + (z - cz) ** 2) ** 0.5 <= args.radius:
                pocket.add(res)
                break

    out_dir = f"{gene}/4_pocket_screening"
    os.makedirs(out_dir, exist_ok=True)
    out = f"{out_dir}/catalytic_pocket.tsv"
    with open(out, "w") as fh:
        for res in sorted(pocket):
            fh.write(f"{res}\n")
    print(f"wrote {out} ({len(pocket)} pocket residues)")

    # Pocket PDB subset (for DrugCLIP's pocket.lmdb input).
    pdb_out = f"{out_dir}/{goi_ac}_pocket.pdb"
    with open(pdb_out, "w") as fh, open(f"{gene}/alphafold/{goi_ac}.pdb") as src:
        for line in src:
            if line.startswith("ATOM"):
                if int(line[22:26].strip()) in pocket:
                    fh.write(line)
            elif line.startswith(("TER", "END")):
                fh.write(line)
    print(f"wrote {pdb_out}")


if __name__ == "__main__":
    main()
