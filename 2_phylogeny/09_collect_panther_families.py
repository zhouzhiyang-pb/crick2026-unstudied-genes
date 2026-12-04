#!/usr/bin/env python3
"""
Step 9: collect and concatenate the GOI's PANTHER families into two FASTA inputs.

Leaf labels are "species|accession|gene"; the gene symbol is read from each
family's attr.tab (the cluster.fasta header only has an Ensembl/ordered-locus
id, so there is no need to re-fetch names from UniProt).

Steps:
  1. read every <gene>/PANTHER/<family>/cluster.fasta (downloaded in step 02),
  2. read the gene symbol for each accession from attr.tab,
  3. write TWO fastas under <gene>/2_phylogeny/:
       - concatenated_families_full/concatenated_families_full.fasta  (for ConSurf)
       - concatenated_families/concatenated_families.fasta            (for the tree)

Usage (from the repo root):
  python3 09_collect_panther_families.py <gene>
"""

import argparse
import csv
import glob
import json
import os
import sys
import time
import urllib.request

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

# goi.py lives at the repo root, one level above this folder.
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import goi

# PANTHER organism codes == UniProt 5-letter mnemonic codes (e.g. SCHPO).
# One representative per major group, across the five kingdoms (Ben's set).
MODEL_SPECIES = {
    # Fungi
    "SCHPO", "SCHJY", "YEAST", "YARLI", "CANAL", "NEUCR",
    # Metazoa
    "HUMAN", "MOUSE", "RAT", "DANRE", "XENLA", "DROME", "WORM",
    # Plantae
    "ARATH", "MAIZE", "CHLRE", "MARPO",
    # Bacteria
    "BACSU", "ECOLI",
    # Archaea
    "SACS2", "THEKO",
}

# PANTHER families are auto-discovered: every <gene>/PANTHER/<family>/cluster.fasta
# is used (downloaded in step 02 + 05_fetch_focused_families.py). No hardcoded list.

# Anchors (extra characterised reference enzymes) live in GOI.tsv's third
# column; they normally arrive via the PANTHER families (step 05), and the
# UniProt URL below is only a fallback for anchors with no PANTHER family.
UNIPROT_JSON = "https://rest.uniprot.org/uniprotkb/{accession}.json"


def parse_panther_header(header):
    """Return (species, gene, accession) from a PANTHER cluster.fasta header."""
    parts = header.split("|")
    species = parts[0]
    gene = parts[1].split("=", 1)[-1]       # strip a "Type=" prefix if present
    gene = gene.replace("PomBase_", "")     # "PomBase_SPBC115.03" -> "SPBC115.03"
    accession = parts[2].split("=", 1)[-1]  # "UniProtKB=O42896" -> "O42896"
    return species, gene, accession


def fetch_anchor(accession):
    """Return {species, gene, seq} for an anchor accession from UniProt.

    The species mnemonic is the suffix of the UniProt entry name
    (e.g. "DHDH_MACFA" -> "MACFA"), matching the MODEL_SPECIES codes.
    """
    req = urllib.request.Request(
        UNIPROT_JSON.format(accession=accession), headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        d = json.loads(resp.read().decode())

    mnemonic = d.get("uniProtkbId", "").rsplit("_", 1)[-1]
    gene = ""
    for g in d.get("genes", []):
        name = g.get("geneName", {})
        if isinstance(name, dict) and name.get("value"):
            gene = name["value"]
            break
    seq = d.get("sequence", {}).get("value", "")
    return {"species": mnemonic, "gene": gene, "seq": seq}


def read_attr_gene_symbols(gene):
    """Return {accession: gene_symbol} from each family's attr.tab.

    The cluster.fasta header only carries an Ensembl/ordered-locus id, not the
    gene symbol, but PANTHER's attr.tab has a 'gene_symbol' column -- so there
    is no need to re-fetch names from UniProt.
    """
    mapping = {}
    for path in glob.glob(os.path.join(gene, "PANTHER", "*", "attr.tab")):
        with open(path) as fh:
            reader = csv.DictReader(fh, delimiter="\t", quotechar="'")
            for row in reader:
                protein_id = row.get("Protein_Id", "")
                gene_symbol = (row.get("gene_symbol") or "").strip()
                if not gene_symbol or "UniProtKB=" not in protein_id:
                    continue
                accession = protein_id.split("UniProtKB=")[-1].strip()
                if accession:
                    mapping.setdefault(accession, gene_symbol)
    return mapping


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("gene", choices=sorted(goi.load_goi()))
    args = ap.parse_args()
    gene = args.gene

    # Pass 1: collect EVERY sequence from the PANTHER families (no species
    # filter). The full set feeds ConSurf; the tree uses a filtered subset.
    all_entries = []
    seen = set()
    for path in sorted(glob.glob(os.path.join(gene, "PANTHER", "*", "cluster.fasta"))):
        for rec in SeqIO.parse(path, "fasta"):
            species, _, accession = parse_panther_header(rec.description)
            if (species, accession) in seen:
                continue
            seen.add((species, accession))
            all_entries.append((species, accession, str(rec.seq)))

    # Pass 2: gene symbols come from each family's attr.tab (no UniProt fetch).
    gene_names = read_attr_gene_symbols(gene)

    def to_records(entries):
        records = []
        for species, accession, seq in entries:
            gene_name = gene_names.get(accession, accession)
            records.append(SeqRecord(Seq(seq),
                                     id=f"{species}|{accession}|{gene_name}",
                                     description=""))
        return records

    full_dir = os.path.join(gene, "2_phylogeny", "concatenated_families_full")
    tree_dir = os.path.join(gene, "2_phylogeny", "concatenated_families")
    os.makedirs(full_dir, exist_ok=True)
    os.makedirs(tree_dir, exist_ok=True)

    # (a) Full fasta, for ConSurf: every homolog, no species filter and no
    # anchors (anchors are from other families and would distort conservation).
    full_out = os.path.join(full_dir, "concatenated_families_full.fasta")
    SeqIO.write(to_records(all_entries), full_out, "fasta")
    print(f"wrote {full_out} ({len(all_entries)} sequences, for ConSurf)")

    # (b) Filtered fasta, for the tree: model species + anchor enzymes.
    anchor_accessions = set(goi.anchors(gene))
    kept = [(s, a, seq) for s, a, seq in all_entries
            if s in MODEL_SPECIES or a in anchor_accessions]
    records = to_records(kept)

    # Anchors that didn't arrive via a PANTHER family (no family / a failed
    # download) are fetched directly from UniProt and appended.
    present = {a for _, a, _ in kept}
    for accession in sorted(anchor_accessions - present):
        try:
            a = fetch_anchor(accession)
        except Exception as e:  # noqa: BLE001
            print(f"  warning: anchor {accession} fetch failed ({e}); skipped")
            continue
        records.append(SeqRecord(Seq(a["seq"]),
                                 id=f"{a['species']}|{accession}|{a['gene']}",
                                 description=""))
        time.sleep(0.3)  # be gentle to UniProt

    out = os.path.join(tree_dir, "concatenated_families.fasta")
    SeqIO.write(records, out, "fasta")
    print(f"wrote {out} ({len(records)} sequences, for tree)")


if __name__ == "__main__":
    main()
