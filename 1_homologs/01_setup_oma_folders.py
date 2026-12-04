#!/usr/bin/env python3
"""
Step 1: create the OMA folder for a gene and print the manual download steps.

OMA's downloads sit behind Cloudflare, so the actual fetch has to happen in a
browser. This script just creates <gene>/OMA/ and tells you what to download
and where to put it. Step 04 only needs fasta.txt (one file per HOG level).

Usage (from the repo root):
  python3 1_homologs/01_setup_oma_folders.py <gene>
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
    ac = goi.accession(gene)

    oma_dir = os.path.join(gene, "OMA")
    sub = os.path.join(oma_dir, "HOG_xxx_with_N_members")
    os.makedirs(sub, exist_ok=True)
    print(f"created {oma_dir}/")
    print(f"created   {sub}/")

    print()
    print("Now download in a browser (scripts are blocked by Cloudflare):")
    print(f"  1. open https://omabrowser.org/oma/home/ and search for {ac}")
    print(f"  2. open the protein, then its HOG (Hierarchical Orthologous Group)")
    print(f"  3. Export -> download the HOG's fasta (member sequences)")
    print(f"  4. drop fasta.txt into {sub}/")
    print(f"  5. rename {sub}/ to match the HOG, e.g. HOG_F0839228_with_1102_members/")
    print(f"     (if the HOG has several levels, make one subfolder per level)")
    print()
    print("Step 04 only needs fasta.txt; other exports (orthoxml, MSAs) are optional.")
    print("Check fasta.txt starts with '>' (a line starting '<!DOCTYPE html>'")
    print("means Cloudflare gave you a challenge page -- re-download).")


if __name__ == "__main__":
    main()
