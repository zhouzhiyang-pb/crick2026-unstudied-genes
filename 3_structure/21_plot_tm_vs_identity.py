#!/usr/bin/env python3
"""Step 21: plot Foldseek TM-score vs sequence % identity for every homolog.

Joins two per-gene files on the homolog accession:
  - <gene>/3_structure/tm_scores.tsv          (query, target, tm_score)  [step 20]
  - <gene>/1_homologs/pairwise_percent_id.csv (label, accession,
                                               percent_identity_vs_goi)  [step 07]

The GOI self-hit (query == target) is dropped. One scatter plot per gene.
Only a curated subset of "interesting" homologs is labelled to avoid clutter;
the labels live in labels.tsv (edit that file, not this one).

Usage (from repo root):
  /opt/anaconda3/envs/bioinfo/bin/python3 3_structure/21_plot_tm_vs_identity.py

Output (one per gene):
  <gene>/3_structure/tm_vs_identity.png
"""

import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# goi.py lives at the repo root, one level above this folder.
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import goi


def read_tm(path):
    """target -> tm_score (drop the query==target self row)."""
    out = {}
    for line in open(path):
        q, t, s = line.strip().split("\t")
        if q == t:
            continue
        out[t] = float(s)
    return out


def read_pct(path):
    """accession -> (label, percent_identity)."""
    out = {}
    with open(path) as fh:
        for row in csv.DictReader(fh):
            out[row["accession"]] = (row["label"], float(row["percent_identity_vs_goi"]))
    return out


def plot_one(gene, title, out_path, short_names):
    """Scatter TM-score vs % identity for one gene and save it."""
    tm = read_tm(f"{gene}/3_structure/tm_scores.tsv")
    pct = read_pct(f"{gene}/1_homologs/pairwise_percent_id.csv")

    xs, ys, labels = [], [], []
    for acc, (_, pid) in pct.items():
        if acc not in tm:
            continue
        xs.append(pid)
        ys.append(tm[acc])
        labels.append(short_names.get(acc, ""))

    fig, ax = plt.subplots(figsize=(6.5, 5.5))
    ax.scatter(xs, ys, s=38, facecolor="#2c7fb8", edgecolor="white",
               linewidth=0.6, zorder=3)
    for x, y, lab in zip(xs, ys, labels):
        if lab:
            ax.annotate(lab, (x, y), textcoords="offset points",
                        xytext=(5, 4), fontsize=8, color="#222222")

    ax.set_title(title, fontsize=11)
    ax.set_xlabel("Percent identity vs GOI (%)", fontsize=10)
    ax.set_ylabel("Foldseek TM-score", fontsize=10)
    ax.set_ylim(0.68, 1.01)
    ax.grid(alpha=0.25, linewidth=0.5)
    fig.tight_layout()
    fig.savefig(out_path, dpi=200)
    plt.close(fig)
    print(f"wrote {out_path}")


def main():
    short_names = goi.short_names()
    for gene, accession in goi.load_goi().items():
        title = f"{gene} ({accession})"
        out_dir = os.path.join(gene, "3_structure")
        os.makedirs(out_dir, exist_ok=True)
        plot_one(gene, title, os.path.join(out_dir, "tm_vs_identity.png"), short_names)


if __name__ == "__main__":
    main()
