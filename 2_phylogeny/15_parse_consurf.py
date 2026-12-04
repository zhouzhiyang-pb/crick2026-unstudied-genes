#!/usr/bin/env python3
"""
Step 15: convert a ConSurf *_consurf_grades.txt into consurf_scores.tsv, the input
expected by the downstream candidate-residue step.

Extracts four columns from the tab-separated grades table:
  position (POS, col 1)
  grade     (COLOR, col 5: 1-9, 9 = most conserved)
  buried/exposed  (B/E, col 7: b = buried, e = exposed)
  functional/structural (F/S, col 8: f = conserved + exposed (functional),
                         s = conserved + buried (structural))

Usage (from the repo root):
  python3 15_parse_consurf.py <grades.txt> <gene>/2_phylogeny/concatenated_families_full/consurf_scores.tsv
"""

import sys


def main():
    grades_file, out = sys.argv[1], sys.argv[2]
    rows = []
    for line in open(grades_file):
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 8:
            continue
        pos = fields[0].strip()
        grade = fields[4].strip()
        be = fields[6].strip() if len(fields) > 6 else ""
        fs = fields[7].strip() if len(fields) > 7 else ""
        if pos.isdigit() and grade.isdigit():
            rows.append((int(pos), int(grade), be, fs))

    with open(out, "w") as fh:
        for pos, grade, be, fs in rows:
            fh.write(f"{pos}\t{grade}\t{be}\t{fs}\n")
    print(f"wrote {out} ({len(rows)} residues)")


if __name__ == "__main__":
    main()
