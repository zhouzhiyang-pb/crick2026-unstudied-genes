#!/usr/bin/env python3
"""
Step 19: summarise AlphaFold pLDDT confidence for every structure in the
focused set, using the AlphaFold DB API (no PDB parsing needed).

The API returns one overall confidence score (globalMetricValue, 0-100) plus
the fraction of residues in each confidence bin, so this is a quick quality
check on the structures we use for mapping candidate residues.

Usage (from the repo root):
  python3 3_structure/19_plddt_summary.py

Output:
  <gene>/3_structure/plddt_summary.tsv   (one row per protein, one file per gene)
"""

import csv
import glob
import json
import os
import sys
import time
import urllib.error
import urllib.request

# goi.py lives at the repo root, one level above this folder.
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import goi

# The AlphaFold DB API needs a browser User-Agent, otherwise it returns 403.
HEADERS = {
    "User-Agent": "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) "
                  "AppleWebKit/537.36 (KHTML, like Gecko) Chrome/120.0 Safari/537.36",
}

API = "https://alphafold.ebi.ac.uk/api/prediction/{accession}"

# pLDDT bins reported by the API (fraction of residues in each range).
BINS = [
    "fractionPlddtVeryLow",    # pLDDT 0-50
    "fractionPlddtLow",        # pLDDT 50-70
    "fractionPlddtConfident",  # pLDDT 70-90
    "fractionPlddtVeryHigh",   # pLDDT 90-100
]


def fetch(accession, retries=3, delay=0.3):
    """Return the pLDDT summary dict for one UniProt accession, or None."""
    url = API.format(accession=accession)
    request = urllib.request.Request(url, headers=HEADERS)
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(request, timeout=30) as resp:
                data = json.loads(resp.read().decode())
            if not data:
                return None
            entry = data[0]  # one prediction per accession in practice
            row = {"accession": accession,
                   "gene_name": entry.get("gene"),
                   "uniprot_id": entry.get("uniprotId"),
                   "globalMetricValue": entry.get("globalMetricValue")}
            for key in BINS:
                row[key] = entry.get(key)
            return row
        except urllib.error.HTTPError as e:
            if e.code == 404:
                # No AlphaFold prediction for this accession.
                return {"accession": accession, "gene_name": None,
                        "uniprot_id": None, "globalMetricValue": None,
                        **{k: None for k in BINS}}
            if e.code == 429:
                time.sleep(delay * (attempt + 1) * 5)  # rate-limited: wait longer
            else:
                time.sleep(delay * (attempt + 1))      # exponential backoff
        except urllib.error.URLError:
            time.sleep(delay * (attempt + 1))
    return None


def main():
    for gene in goi.load_goi():
        pdb_dir = os.path.join(gene, "alphafold")
        rows = []
        for path in sorted(glob.glob(os.path.join(pdb_dir, "*.pdb"))):
            accession = os.path.splitext(os.path.basename(path))[0]
            row = fetch(accession)
            if row is None:
                print(f"  !! failed after retries: {accession}")
                continue
            rows.append(row)
            print(f"  {gene:14s} {accession:12s} pLDDT={row['globalMetricValue']}")

        fields = ["accession", "gene_name", "uniprot_id",
                  "globalMetricValue"] + BINS
        out_dir = os.path.join(gene, "3_structure")
        os.makedirs(out_dir, exist_ok=True)
        out = os.path.join(out_dir, "plddt_summary.tsv")
        with open(out, "w", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
            writer.writeheader()
            for row in rows:
                writer.writerow({f: row.get(f) for f in fields})

        n_ok = sum(1 for r in rows if r["globalMetricValue"] is not None)
        print(f"  wrote {out} ({len(rows)} proteins, {n_ok} with a structure)\n")


if __name__ == "__main__":
    main()
