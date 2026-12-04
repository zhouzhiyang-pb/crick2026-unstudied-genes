#!/usr/bin/env python3
"""
Step 8: highlight the literature-curated residues on each homolog's OWN sequence in a
Jalview-viewable, untrimmed MSA -- and optionally CORRECT off-by-a-few residue
positions that papers often get wrong.

Reads <gene>/1_homologs/literature_curation.tsv. The "residue" column may be:
  - "168" / "D168" / "Asp168"          a single residue (aa optional)
  - "75-96"                            a range, no amino acids
  - "G75-R96" / "Gly75-Arg96"          a range; only the start and end amino
                                        acids are validated/corrected
For an amino-acid-tagged residue, the script checks that position in the
homolog's sequence; if the amino acid is not there it searches +/- 3 positions
and corrects the position. Corrections are printed and written to
<gene>/1_homologs/residue_corrections.txt. Positions are the sequence's own numbering, so
Jalview maps them onto the alignment automatically (no MSA-column mapping).

Usage (from repo root):
  python3 08_highlight_literature_residues.py <gene>

Output:
  <gene>/1_homologs/literature_residues_msa.fasta    (aligned, untrimmed)
  <gene>/1_homologs/literature_residues_features.txt (Jalview features; colour #9900FF)
  <gene>/1_homologs/residue_corrections.txt          (position corrections, if any)
"""

import argparse
import os
import re
import subprocess
import sys

# goi.py lives at the repo root, one level above this folder.
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import goi

AA_3_TO_1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
    "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
    "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
    "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
}


def _aa1(aa):
    """Normalise a 1- or 3-letter amino-acid code to a 1-letter code."""
    aa = aa.capitalize()
    if len(aa) == 3:
        return AA_3_TO_1.get(aa, aa.upper())
    return aa.upper()


def parse_residues(s):
    """Return a list of segments [(start, end, start_aa, end_aa), ...].

    A single residue is (pos, pos, aa, aa); a range is (a, b, aa_a, aa_b).
    aa is None when not given.
    """
    segments = []
    for token in s.split(","):
        token = token.strip()
        if not token:
            continue
        # range with amino acids: "G75-R96" or "Gly75-Arg96"
        m = re.match(r"^([A-Za-z]{1,3})(\d+)-([A-Za-z]{1,3})(\d+)$", token)
        if m:
            sa, a, eb, b = m.groups()
            segments.append((int(a), int(b), _aa1(sa), _aa1(eb)))
            continue
        # range without amino acids: "75-96"
        m = re.match(r"^(\d+)-(\d+)$", token)
        if m:
            a, b = m.groups()
            segments.append((int(a), int(b), None, None))
            continue
        # single residue with amino acid: "D168" or "Asp168"
        m = re.match(r"^([A-Za-z]{1,3})(\d+)$", token)
        if m:
            aa, pos = m.groups()
            segments.append((int(pos), int(pos), _aa1(aa), _aa1(aa)))
            continue
        # single residue, position only: "168"
        if token.isdigit():
            segments.append((int(token), int(token), None, None))
    return segments


def find_residue(seq, pos, expected_aa, window=3):
    """Validate pos against the sequence; correct it if needed.

    Returns (corrected_pos, note) where note is None if no correction.  When the
    amino acid is not found within +/- window, the note lists every position in
    the sequence where it DOES appear, so the user can manually edit the
    residue column to the right position.
    """
    if expected_aa is None:
        return pos, None
    if 1 <= pos <= len(seq) and seq[pos - 1].upper() == expected_aa.upper():
        return pos, None
    for offset in range(1, window + 1):
        for p in (pos - offset, pos + offset):
            if 1 <= p <= len(seq) and seq[p - 1].upper() == expected_aa.upper():
                return p, f"corrected {pos} -> {p} ({expected_aa})"
    actual = seq[pos - 1] if 1 <= pos <= len(seq) else "?"
    found_at = [i + 1 for i, c in enumerate(seq) if c.upper() == expected_aa.upper()]
    if found_at:
        loc = ", ".join(map(str, found_at[:12]))
        more = f" (+{len(found_at) - 12} more)" if len(found_at) > 12 else ""
        return pos, (f"WARNING: {expected_aa} not found near {pos} (actual {actual}); "
                     f"{expected_aa} appears at: {loc}{more}")
    return pos, f"WARNING: {expected_aa} not found anywhere in the sequence (actual {actual})"


def correct_segment(seq, start, end, start_aa, end_aa, window=3):
    """Correct a segment's start/end positions. Returns (start, end, note)."""
    if start == end:  # a point residue: validate once, not twice
        s2, note = find_residue(seq, start, start_aa, window)
        return s2, s2, note
    s2, n1 = find_residue(seq, start, start_aa, window)
    e2, n2 = find_residue(seq, end, end_aa, window)
    notes = [n for n in (n1, n2) if n]
    return s2, e2, ("; ".join(notes) if notes else None)


def read_literature(gene):
    """Return {accession: [(start, end, start_aa, end_aa, role), ...]}."""
    out = {}
    with open(f"{gene}/1_homologs/literature_curation.tsv") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        acc_i = header.index("accession")
        res_i = header.index("residue")
        role_i = header.index("role")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) <= acc_i or not p[acc_i]:
                continue
            acc = p[acc_i]
            residue = p[res_i] if len(p) > res_i else ""
            role = p[role_i] if len(p) > role_i else ""
            if not residue:
                continue
            for start, end, sa, ea in parse_residues(residue):
                out.setdefault(acc, []).append((start, end, sa, ea, role))
    return out


def read_fasta(path):
    """Return {id: sequence} from a FASTA; id is the last header field (accession)."""
    seqs = {}
    cur_id, parts = None, []
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            if cur_id is not None:
                seqs[cur_id] = "".join(parts)
            cur_id = line[1:].split()[0].split("|")[-1]
            parts = []
        elif line:
            parts.append(line)
    if cur_id is not None:
        seqs[cur_id] = "".join(parts)
    return seqs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("gene", help="gene name (see GOI.tsv)")
    args = ap.parse_args()
    gene = args.gene

    goi_ac = goi.accession(gene)
    lit = read_literature(gene)
    if not lit:
        print(f"{gene}: no homologs with residues in literature_curation.tsv")
        return

    focused = read_fasta(f"{gene}/1_homologs/focused_sequences.fasta")
    if goi_ac not in focused:
        print(f"GOI {goi_ac} not in focused_sequences.fasta; run step 06 first")
        return

    accessions = [goi_ac] + [a for a in lit if a != goi_ac and a in focused]
    missing = [a for a in lit if a not in focused]
    if missing:
        print(f"warning: missing from focused_sequences.fasta, skipped: {missing}")

    os.makedirs(f"{gene}/1_homologs", exist_ok=True)
    tmp_fa = f"{gene}/1_homologs/_lit_tmp.fasta"
    with open(tmp_fa, "w") as fh:
        for a in accessions:
            fh.write(f">{a}\n{focused[a]}\n")
    out_fa = f"{gene}/1_homologs/literature_residues_msa.fasta"
    with open(out_fa, "w") as fh:
        subprocess.run(["mafft", "--auto", "--quiet", tmp_fa], stdout=fh, check=True)

    aln = read_fasta(out_fa)

    corrections = []
    feat_out = f"{gene}/1_homologs/literature_residues_features.txt"
    with open(feat_out, "w") as fh:
        fh.write("residue\t9900FF\n")
        for acc, segments in lit.items():
            if acc not in aln:
                continue
            seq = focused.get(acc, "")
            for start, end, sa, ea, role in segments:
                s2, e2, note = correct_segment(seq, start, end, sa, ea)
                if note:
                    corrections.append(f"{acc}\t{note}")
                desc = role if role else f"residue {s2}"
                fh.write(f"{desc}\t{acc}\t-1\t{s2}\t{e2}\tresidue\n")

    with open(f"{gene}/1_homologs/residue_corrections.txt", "w") as fh:
        fh.write("\n".join(corrections) + ("\n" if corrections else ""))

    print(f"{gene}: wrote {out_fa}, {feat_out} ({len(accessions)} sequences)")
    if corrections:
        print(f"  {len(corrections)} position corrections -> "
              f"{gene}/1_homologs/residue_corrections.txt")
        for c in corrections:
            print(f"    {c}")


if __name__ == "__main__":
    main()
