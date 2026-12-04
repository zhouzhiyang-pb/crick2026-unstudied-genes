#!/usr/bin/env python3
"""Step 26: map DrugCLIP ranked_*.txt (SMILES + score) back to substrate names.

Writes <gene>/4_pocket_screening/ranked_<gene>.txt.named alongside the raw
ranked file. The 16-substrate SMILES->name map is hardcoded because
drugclip_substrates.tsv kept the smiles column blank; scyllo- vs myo-inositol
share one SMILES string (a known data bug), so both occurrences are labelled
"inositol (scyllo/myo)".

Usage (from repo root):
  python3 4_pocket_screening/26_name_ranked_results.py
"""

import os
import sys

# goi.py lives at the repo root, one level above this folder.
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import goi

SMI2NAME = {
    "C1[C@H]([C@@H]([C@H](C(O1)O)O)O)O": "D-xylose",
    "C1[C@@H]([C@@H]([C@H](C(O1)O)O)O)O": "L-arabinose",
    "C([C@@H]1[C@@H]([C@@H]([C@H](C(O1)O)O)O)O)O": "D-galactose",
    "C([C@@H]1[C@H]([C@@H]([C@H](C(O1)O)O)O)O)O": "D-glucose",
    "C1[C@H]([C@H]([C@H](C(O1)O)O)O)O": "D-ribose",
    "C([C@H]([C@H]([C@@H](C=O)O)O)O)O": "D-arabinose",
    "C1(C(C(C(C(C1O)O)O)O)O)O": "inositol (scyllo/myo)",
    "C([C@@H]1[C@H]([C@@H](C(=O)O1)O)O)O": "D-arabinono-1,4-lactone",
    "C([C@@H]([C@@H]1[C@H]([C@@H](C(=O)O1)O)O)O)O": "L-galactono-1,4-lactone",
    "C([C@@H]([C@@H]1[C@@H]([C@@H](C(=O)O1)O)O)O)O": "L-gulono-1,4-lactone",
    "C([C@H]1[C@H]([C@@H](C(=O)O1)O)O)O": "L-xylono-1,4-lactone",
    "C([C@@H]1C(=C(C(=O)O1)O)O)O": "D-erythroascorbic acid",
    "C([C@H](C([C@H](CO)O)O)O)O": "xylitol",
    "C([C@H]([C@H]([C@@H]([C@H](CO)O)O)O)O)O": "sorbitol",
    "C(C(CO)O)O": "glycerol",
}

def main():
    for gene in goi.load_goi():
        out_dir = f"{gene}/4_pocket_screening"
        os.makedirs(out_dir, exist_ok=True)
        ranked = f"{out_dir}/ranked_{gene}.txt"
        out = f"{ranked}.named"
        rows = []
        for line in open(ranked):
            parts = line.strip().split("\t")
            if len(parts) != 2:
                continue
            smi, score = parts[0], parts[1]
            name = SMI2NAME.get(smi, f"UNKNOWN {smi}")
            rows.append((name, score))
        with open(out, "w") as fh:
            for name, score in rows:
                fh.write(f"{name}\t{score}\n")
        print(f"wrote {out} ({len(rows)} lines)")


if __name__ == "__main__":
    main()
