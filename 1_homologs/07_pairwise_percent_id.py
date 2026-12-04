#!/usr/bin/env python3
"""
Step 7: pairwise sequence identity (% ID) of every focused sequence against
the gene of interest (GOI).

The GOI is identified by its UniProt accession (see GOI.tsv).

Input : <GENE>/1_homologs/focused_sequences.fasta   (unaligned, from step 06)
Output: <GENE>/1_homologs/pairwise_percent_id.csv   (one row per focused sequence,
                                           sorted by % ID, highest first)

% ID is computed from a global pairwise alignment (Needleman-Wunsch, via
Biopython's PairwiseAligner):
    % ID = identical positions / alignment length * 100

Requires: biopython (already in the "bioinfo" conda env, as a clipkit dependency).

Run with the bioinfo env active:
  conda activate bioinfo
  python3 07_pairwise_percent_id.py
"""

import argparse
import csv
import os
import sys

from Bio import Align

# goi.py lives at the repo root, one level above this folder.
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import goi

# Global alignment (the default): align the two full-length sequences end to end.
_aligner = Align.PairwiseAligner()


def read_fasta(path):
    """Return a list of (label, accession, sequence) from a FASTA file."""
    records = []
    label = accession = None
    seq = []
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            if label is not None:
                records.append((label, accession, "".join(seq)))
            header = line[1:]
            if "|" in header:
                label, accession = header.split("|", 1)
            else:
                label, accession = header, header
            seq = []
        elif line:
            seq.append(line)
    if label is not None:
        records.append((label, accession, "".join(seq)))
    return records


def percent_identity(seq1, seq2):
    """Global % identity between two sequences (identical / aligned length)."""
    aln = _aligner.align(seq1, seq2)[0]  # best alignment
    a, b = aln[0], aln[1]
    matches = sum(1 for x, y in zip(a, b) if x == y)
    return matches / len(a) * 100.0


def main():
    ap = argparse.ArgumentParser(description="Pairwise % identity of the focused "
                                "sequences against the GOI.")
    ap.add_argument("gene", help="gene name (see GOI.tsv)")
    args = ap.parse_args()
    gene = args.gene

    fasta = f"{gene}/1_homologs/focused_sequences.fasta"
    if not os.path.isfile(fasta):
        print(f"missing input file: {fasta}")
        return

    records = read_fasta(fasta)

    # The GOI is our gene of interest, identified by its UniProt accession.
    goi_ac = goi.accession(gene)
    goi_rec = next((r for r in records if r[1] == goi_ac), None)
    if goi_rec is None:
        print(f"{gene}: GOI {goi_ac} not found")
        return

    goi_label, goi_ac, goi_seq = goi_rec
    rows = []
    for label, accession, seq in records:
        if accession == goi_ac:
            continue
        rows.append([label, accession, f"{percent_identity(goi_seq, seq):.1f}"])

    rows.sort(key=lambda r: float(r[2]), reverse=True)

    os.makedirs(f"{gene}/1_homologs", exist_ok=True)
    out = f"{gene}/1_homologs/pairwise_percent_id.csv"
    with open(out, "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["label", "accession", "percent_identity_vs_goi"])
        writer.writerows(rows)
    print(f"{gene}: wrote {len(rows)} rows -> {out}  (GOI = {goi_label} / {goi_ac})")


if __name__ == "__main__":
    main()
