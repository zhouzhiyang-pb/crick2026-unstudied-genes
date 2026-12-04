#!/usr/bin/env python3
"""
Step 24: extract P2Rank's top-ranked pocket (pocket1) as a PDB subset, for
DrugCLIP.

P2Rank writes its predictions to <gene>/p2rank/<goi>.pdb_predictions.csv; the
top-ranked pocket (rank 1) is the first data row. This script reads its
"residue_ids" column and writes a PDB containing only those residues.

Usage (from the repo root):
  python3 4_pocket_screening/24_extract_p2rank_pocket.py <gene>

Output:
  <gene>/4_pocket_screening/<goi>_p2rank_pocket.pdb
"""

import argparse
import os
import sys

# goi.py lives at the repo root, one level above this folder.
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import goi


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("gene", choices=sorted(goi.load_goi()))
    args = ap.parse_args()
    gene = args.gene
    goi_ac = goi.accession(gene)

    # pocket1 = the first data row (rank 1); residue_ids is column 9.
    pred = f"{gene}/p2rank/{goi_ac}.pdb_predictions.csv"
    with open(pred) as fh:
        next(fh)  # header
        row = next(fh)
    residues = set(int(x.split("_")[1]) for x in row.split(",")[9].strip().split())
    print(f"P2Rank pocket1: {len(residues)} residues")

    pdb_in = f"{gene}/alphafold/{goi_ac}.pdb"
    out_dir = f"{gene}/4_pocket_screening"
    os.makedirs(out_dir, exist_ok=True)
    pdb_out = f"{out_dir}/{goi_ac}_p2rank_pocket.pdb"
    with open(pdb_out, "w") as fh, open(pdb_in) as src:
        for line in src:
            if line.startswith("ATOM"):
                if int(line[22:26].strip()) in residues:
                    fh.write(line)
            elif line.startswith(("TER", "END")):
                fh.write(line)
    print(f"wrote {pdb_out}")


if __name__ == "__main__":
    main()
