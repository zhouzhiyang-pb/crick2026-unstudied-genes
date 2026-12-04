#!/usr/bin/env python3
"""
Step 28: extract the PPI interactor gene lists for the genes of interest, for
feeding into AnGeLi (GO / FYPO / Pfam enrichment) or any downstream analysis.

Reads the compiled PPI summary and writes, for each gene, two lists of
S. pombe systematic IDs:
  <gene>/5_ppi/ppi_interactors_all.txt       (every partner, any number of datasets)
  <gene>/5_ppi/ppi_interactors_reliable.txt  (partners seen in >= 2 datasets)

The input PPI summary is Ben's compiled interaction data, kept outside this
repo in Crick2026/ppi/ppi_summary.csv.

Usage (from the repo root):
  python3 5_ppi/28_extract_ppi_interactors.py
"""

import csv
import os
import sys
from collections import defaultdict

# goi.py lives at the repo root, one level above this folder.
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import goi

# Ben's compiled PPI summary (kept in the Crick2026 folder, not in this repo).
PPI_SUMMARY = "../Crick2026/ppi/ppi_summary.csv"


def main():
    genes = goi.load_goi()
    # gene -> {partner_id: (name, is_reliable)}
    interactors = defaultdict(dict)
    with open(PPI_SUMMARY) as fh:
        for row in csv.DictReader(fh):
            gene = row["gene"]
            if gene not in genes:
                continue
            partner = row["partner_id"]
            if not partner or partner == gene:  # skip empty / self-interactions
                continue
            reliable = (row["flag"] == "reliable")
            name = row["partner_name"]
            prev = interactors[gene].get(partner)
            # keep a partner as reliable if any dataset flags it reliable
            interactors[gene][partner] = (name, reliable or (prev[1] if prev else False))

    for gene in genes:
        partners = interactors[gene]
        all_ids = sorted(partners)
        reliable_ids = sorted(p for p, (n, r) in partners.items() if r)

        out_dir = os.path.join(gene, "5_ppi")
        os.makedirs(out_dir, exist_ok=True)
        for label, ids in [("all", all_ids), ("reliable", reliable_ids)]:
            out = os.path.join(out_dir, f"ppi_interactors_{label}.txt")
            with open(out, "w") as fh:
                fh.write("\n".join(ids) + "\n")
            print(f"{gene}: {label} -> {len(ids)} genes -> {out}")


if __name__ == "__main__":
    main()
