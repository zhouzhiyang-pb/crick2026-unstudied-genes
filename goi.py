#!/usr/bin/env python3
"""Read GOI.tsv (gene_name -> uniprot_ac) and resolve gene names.

GOI.tsv is a tab-separated table at the repo root:
    gene_name      uniprot_ac    anchors
    SPBC115.03     O42896        Q9TQS6;Q9KWL3;Q53TZ2
    SPAPB1A10.12c Q9HDX8        P9WJF1;Q9ZBU1

- column 1 (gene_name) and column 2 (uniprot_ac) are required;
- column 3 (anchors) is optional: semicolon-separated UniProt accessions of
  extra characterised reference enzymes appended to the tree (fetched on the
  fly by the phylogeny step).

labels.tsv (also at the repo root) holds optional display names for plotting:
    accession    label
    Q9TQS6       DHDH

Every script imports this to learn the list of genes, turn a gene name into
its UniProt accession, and read the anchors / plot labels, instead of
hardcoding them. To study a new gene, add a row to GOI.tsv.

Usage:
  from goi import load_goi, accession, anchors, short_names
  goi = load_goi()             # {"SPBC115.03": "O42896", ...}
  ac = accession("SPBC115.03") # "O42896"
  anc = anchors("SPBC115.03")  # ["Q9TQS6", "Q9KWL3", "Q53TZ2"]
  lab = short_names()          # {"Q9TQS6": "DHDH", ...}
"""

import os

_GOI_TSV = os.path.join(os.path.dirname(os.path.abspath(__file__)), "GOI.tsv")
_LABELS_TSV = os.path.join(os.path.dirname(os.path.abspath(__file__)), "labels.tsv")


def load_goi(path=_GOI_TSV):
    """Return {gene_name: uniprot_ac} from GOI.tsv."""
    goi = {}
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("gene_name") or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) >= 2 and parts[0] and parts[1]:
                goi[parts[0]] = parts[1]
    return goi


def accession(gene, path=_GOI_TSV):
    """Return the UniProt accession for a gene name, or "" if unknown."""
    return load_goi(path).get(gene, "")


def anchors(gene, path=_GOI_TSV):
    """Return the list of anchor UniProt accessions for a gene (may be empty)."""
    table = {}
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("gene_name") or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) >= 2 and parts[0]:
                table[parts[0]] = parts[2] if len(parts) > 2 else ""
    return [a.strip() for a in table.get(gene, "").split(";") if a.strip()]


def short_names(path=_LABELS_TSV):
    """Return {accession: display_label} from labels.tsv (for plot annotations)."""
    labels = {}
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("accession") or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) >= 2 and parts[0] and parts[1]:
                labels[parts[0]] = parts[1]
    return labels


if __name__ == "__main__":
    print(load_goi())
