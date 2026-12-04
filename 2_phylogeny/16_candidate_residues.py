#!/usr/bin/env python3
"""
Step 16: generate the candidate-residue list for mapping onto the 3D structure
(the input to the ChimeraX visualization step).

Combines three sources into one list of GOI residue positions, in UniProt
numbering (which matches the AlphaFold PDB):

  1. Conservation (step 14/15, ConSurf / Rate4Site) -- the most-conserved
     residues, read from <gene>/2_phylogeny/concatenated_families_full/consurf_scores.tsv.
  2. Known residues (step 04) -- UniProt-annotated residues, e.g. the covalent
     FAD-histidine or binding sites.
  3. Literature -- catalytic / binding residues reported in papers, mapped from
     the characterized homolog onto the GOI by pairwise sequence alignment.

Input (all inside <gene>/):
  1_homologs/focused_sequences.fasta   (GOI + homolog sequences, unaligned)
  1_homologs/annotations_table.csv     (step 04)
  1_homologs/literature_curation.tsv   (literature; accession, residue, role, pmid)
  2_phylogeny/concatenated_families_full/consurf_scores.tsv   (step 14/15)

Output:
  <gene>/2_phylogeny/candidate_residues.csv  (goi_residue, aa, source, evidence)

Usage:
  python3 2_phylogeny/16_candidate_residues.py <gene> [--consurf-min 7.0]
"""

import argparse
import csv
import math
import os
import re
import sys

from Bio import Align, AlignIO

# goi.py lives at the repo root, one level above this folder.
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import goi

GAP_CHARS = set("-.")

# BLOSUM62 background frequencies (used by the JSD conservation score).
BACKGROUND = {
    "A": 0.074, "R": 0.052, "N": 0.045, "D": 0.054, "C": 0.025,
    "Q": 0.034, "E": 0.054, "G": 0.074, "H": 0.026, "I": 0.068,
    "L": 0.099, "K": 0.058, "M": 0.025, "F": 0.047, "P": 0.039,
    "S": 0.057, "T": 0.051, "W": 0.013, "Y": 0.032, "V": 0.073,
}
_BG_ENTROPY = -sum(f * math.log2(f) for f in BACKGROUND.values())

# Global alignment, used to map a homolog's residue onto the GOI.
_aligner = Align.PairwiseAligner()


def entropy(probs):
    return -sum(p * math.log2(p) for p in probs if p > 0)


def column_jsd(column):
    """JSD conservation of one column; returns (score, most_common, gap_frac)."""
    counts = {}
    n_gap = 0
    for residue in column:
        residue = residue.upper()
        if residue in GAP_CHARS:
            n_gap += 1
            continue
        counts[residue] = counts.get(residue, 0) + 1
    total = sum(counts.values())
    if total == 0:
        return 0.0, "-", 1.0
    p = {aa: counts.get(aa, 0) / total for aa in BACKGROUND}
    mean = {aa: (p[aa] + BACKGROUND[aa]) / 2 for aa in BACKGROUND}
    jsd = entropy(mean.values()) - (entropy(p.values()) + _BG_ENTROPY) / 2
    gap_fraction = n_gap / len(column)
    return jsd * (1 - gap_fraction), max(counts, key=counts.get), gap_fraction


def read_fasta(path):
    """Return {accession: sequence} from a FASTA with '>label|accession' headers."""
    seqs = {}
    name = None
    parts = []
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            if name is not None:
                seqs[name] = "".join(parts)
            header = line[1:]
            name = header.split("|")[-1] if "|" in header else header
            parts = []
        elif line:
            parts.append(line)
    if name is not None:
        seqs[name] = "".join(parts)
    return seqs


def residue_number_at(goi_seq, col):
    """1-based residue number of the GOI at this alignment column (None if gap)."""
    if goi_seq[col] in GAP_CHARS:
        return None
    return sum(1 for i in range(col + 1) if goi_seq[i] not in GAP_CHARS)


def residue_at(seq, pos):
    """Return the amino acid at UniProt position pos (1-based)."""
    n = 0
    for c in seq:
        if c not in GAP_CHARS:
            n += 1
            if n == pos:
                return c
    return "?"


def map_position(homolog_seq, goi_seq, pos):
    """
    Map a homolog residue position (1-based) to the GOI's residue number
    (1-based) using a global pairwise alignment. Returns None if the homolog
    residue aligns to a gap in the GOI.
    """
    if pos < 1 or pos > len(homolog_seq):
        return None
    aln = _aligner.align(homolog_seq, goi_seq)[0]
    h, g = aln[0], aln[1]  # aligned homolog / GOI (with gaps)
    h_count = 0
    for col in range(len(h)):
        if h[col] in GAP_CHARS:
            continue
        h_count += 1
        if h_count == pos:
            if g[col] in GAP_CHARS:
                return None
            return sum(1 for i in range(col + 1) if g[i] not in GAP_CHARS)
    return None


def parse_residue_positions(residue):
    """Parse a literature residue string into a list of positions.

    Handles "168", "D168", "Asp168", "75-96", "H75-A96", and comma-separated
    mixtures. Amino-acid prefixes (1- or 3-letter) are stripped; the positions
    are what we map onto the GOI.
    """
    positions = []
    for token in residue.split(","):
        token = token.strip()
        if not token:
            continue
        # range, with optional amino acids on both ends: "H75-A96" or "75-96"
        m = re.match(r"^(?:[A-Za-z]{1,3})?(\d+)-(?:[A-Za-z]{1,3})?(\d+)$", token)
        if m:
            positions.extend(range(int(m.group(1)), int(m.group(2)) + 1))
            continue
        # single residue, with optional amino acid: "D168" or "168"
        m = re.match(r"^(?:[A-Za-z]{1,3})?(\d+)$", token)
        if m:
            positions.append(int(m.group(1)))
    return positions


def read_literature(tsv_path):
    """Read literature_curation.tsv -> list of (accession, [positions], role, pmid).

    The residue column may carry amino-acid tags (e.g. "D168", "H75-A96"); only
    the positions are kept. Rows without a residue are skipped.
    """
    entries = []
    with open(tsv_path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        acc_i = header.index("accession")
        res_i = header.index("residue")
        role_i = header.index("role")
        pmid_i = header.index("pmid")
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t")
            accession = parts[acc_i] if len(parts) > acc_i else ""
            residue = parts[res_i] if len(parts) > res_i else ""
            role = parts[role_i] if len(parts) > role_i else ""
            pmid = parts[pmid_i] if len(parts) > pmid_i else ""
            if not accession or not residue:
                continue
            positions = parse_residue_positions(residue)
            if positions:
                entries.append((accession, positions, role, pmid))
    return entries


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("gene", choices=sorted(goi.load_goi()))
    ap.add_argument("--consurf-min", type=float, default=7.0,
                    help="minimum ConSurf score (1-9) to count as conserved")
    args = ap.parse_args()
    gene = args.gene
    goi_ac = goi.accession(gene)

    # Ungapped sequences (step 04 fasta), for literature mapping + residue identity.
    seqs = read_fasta(f"{gene}/1_homologs/focused_sequences.fasta")
    goi_ungapped = seqs[goi_ac]

    candidates = []  # (goi_residue, aa, source, evidence)

    # --- 1. conservation (from ConSurf / Rate4Site, run on the concatenated MSA) ---
    consurf_path = f"{gene}/2_phylogeny/concatenated_families_full/consurf_scores.tsv"
    if os.path.exists(consurf_path):
        for line in open(consurf_path):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            pos, score = int(fields[0]), float(fields[1])
            fs = fields[3].strip() if len(fields) > 3 else ""
            if score >= args.consurf_min:
                label = f"ConSurf={score}"
                if fs == "f":
                    label += " (functional)"
                elif fs == "s":
                    label += " (structural)"
                candidates.append([pos, residue_at(goi_ungapped, pos),
                                   "conservation", label])
    else:
        print(f"  warning: {consurf_path} not found; conservation skipped")

    # --- 2. known residues (annotations, already in UniProt numbering) ---
    for r in csv.reader(open(f"{gene}/1_homologs/annotations_table.csv")):
        if r and r[0] == goi_ac:
            for feature in (r[7] or "").split(";"):
                feature = feature.strip()
                m = re.search(r"(?:residue|site)\s+(\d+)", feature)
                if m:
                    pos = int(m.group(1))
                    candidates.append([pos, residue_at(goi_ungapped, pos), "annotation", feature])

    # --- 3. literature residues (mapped from homologs) ---
    for accession, positions, role, pmid in read_literature(f"{gene}/1_homologs/literature_curation.tsv"):
        homolog_seq = seqs.get(accession)
        if homolog_seq is None:
            print(f"  warning: {accession} not in focused_sequences.fasta; skipped")
            continue
        for pos in positions:
            mapped = map_position(homolog_seq, goi_ungapped, pos)
            if mapped is None:
                continue
            candidates.append([mapped, residue_at(goi_ungapped, mapped), "literature",
                               f"{role} (from {accession} #{pos}, PMID {pmid})"])

    # --- merge, dedup by residue number; keep the most-informative source ---
    # annotation (known UniProt residue) > literature (from papers) > conservation (predicted)
    PRIORITY = {"annotation": 0, "literature": 1, "conservation": 2}
    best = {}
    for res, aa, src, ev in candidates:
        if res not in best or PRIORITY[src] < PRIORITY[best[res][2]]:
            best[res] = [res, aa, src, ev]
    out_rows = list(best.values())

    out_dir = f"{gene}/2_phylogeny"
    os.makedirs(out_dir, exist_ok=True)
    out = f"{out_dir}/candidate_residues.csv"
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["goi_residue", "aa", "source", "evidence"])
        for row in sorted(out_rows, key=lambda x: int(x[0])):
            w.writerow(row)

    n_lit = sum(1 for r in out_rows if r[2] == "literature")
    print(f"wrote {len(out_rows)} candidate residues -> {out}")
    print(f"  (conservation + annotation + {n_lit} literature-mapped)")


if __name__ == "__main__":
    main()
