#!/usr/bin/env python3
"""
Step 3: fetch from PomBase, for each GOI:
  1. its homologs (orthologs)  -> <gene>/1_homologs/pombase_homologs.tsv
  2. its own curation          -> <gene>/1_homologs/pombase_annotation.tsv

(1) comes from the gene_summaries "orthologs" list; each ortholog is mapped to
    UniProt for a stable accession + protein name + organism.
(2) is the S. pombe-specific curation UniProt does not fully carry: the product
    description plus the GO annotations (molecular function / biological process
    / cellular component) with their evidence code, reference, and the ortholog
    each term was inferred from ("with/from").

Usage (from repo root):
  python3 03_fetch_pombase_homologs.py <gene>
"""

import argparse
import json
import os
import time
import urllib.parse
import urllib.request

POMBASE_SUMMARIES = "https://www.pombase.org/api/v2/dataset/latest/data/gene_summaries"
POMBASE_GO = "https://www.pombase.org/data/annotations/Gene_ontology/gene_association.pombase.gz"
UNIPROT_SEARCH = "https://rest.uniprot.org/uniprotkb/search"
QUICKGO = "https://www.ebi.ac.uk/QuickGO/services/ontology/go/terms/"


def fetch_json(url):
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return json.loads(r.read())


def fetch_text(url):
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return r.read().decode("utf-8", "replace")


def uniprot_lookup(gene_name, taxonid):
    """Resolve a gene name + taxonomy id to (accession, protein_name, organism)."""
    query = f'gene_exact:"{gene_name}" AND taxonomy_id:{taxonid}'
    url = f"{UNIPROT_SEARCH}?query={urllib.parse.quote(query)}&format=json&size=1"
    data = fetch_json(url)
    results = data.get("results", [])
    if not results:
        return None
    rec = results[0]
    name = (
        rec.get("proteinDescription", {})
        .get("recommendedName", {})
        .get("fullName", {})
        .get("value", "")
    )
    organism = rec.get("organism", {}).get("scientificName", "")
    return rec["primaryAccession"], name, organism


def fetch_go_annotations():
    """Return {gene_id: [(go_id, qualifier, evidence, reference, with_from, aspect)]}
    parsed from the PomBase GO GAF file (tab-separated)."""
    import gzip
    import io

    req = urllib.request.Request(POMBASE_GO, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=120) as r:
        text = gzip.GzipFile(fileobj=io.BytesIO(r.read())).read().decode("utf-8", "replace")

    ann = {}
    for line in text.splitlines():
        if line.startswith("!"):
            continue
        cols = line.split("\t")
        if len(cols) < 10:
            continue
        gene = cols[1]
        qualifier = cols[3]
        go_id = cols[4]
        reference = cols[5]
        evidence = cols[6]
        with_from = cols[7]
        aspect = cols[8]
        ann.setdefault(gene, []).append(
            (go_id, qualifier, evidence, reference, with_from, aspect)
        )
    return ann


def go_term_names(go_ids):
    """Return {go_id: term_name} via the QuickGO API (batched, comma-separated)."""
    names = {}
    go_ids = sorted(set(go_ids))
    for i in range(0, len(go_ids), 50):
        chunk = go_ids[i:i + 50]
        url = QUICKGO + ",".join(chunk) + "/complete"
        try:
            data = fetch_json(url)
            for result in data.get("results", []):
                names[result["id"]] = result["name"]
        except Exception:  # noqa: BLE001
            pass
        time.sleep(0.3)
    return names


def main():
    ap = argparse.ArgumentParser(description="Fetch a GOI's PomBase homologs and curation.")
    ap.add_argument("gene", help="gene name (see GOI.tsv)")
    args = ap.parse_args()
    gene = args.gene

    summaries = fetch_json(POMBASE_SUMMARIES)
    by_id = {g["uniquename"]: g for g in summaries}
    go_ann = fetch_go_annotations()

    rec = by_id.get(gene)
    if rec is None:
        print(f"{gene}: not found in PomBase gene_summaries")
        return

    # --- 1. homologs (orthologs) -> UniProt ---
    rows = []
    for ortholog in rec.get("orthologs", []):
        name = ortholog.get("name") or ortholog.get("identifier", "")
        taxonid = ortholog.get("taxonid", "")
        if not name:
            continue
        hit = uniprot_lookup(name, taxonid)
        if hit is None:
            continue
        accession, protein_name, organism = hit
        rows.append(["PomBase", accession, protein_name, organism])
        time.sleep(0.3)

    os.makedirs(f"{gene}/1_homologs", exist_ok=True)
    out = f"{gene}/1_homologs/pombase_homologs.tsv"
    with open(out, "w") as fh:
        fh.write("source\tuniprot_ac\tprotein_name\torganism\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")

    # --- 2. GOI's own curation (product + GO terms) ---
    product = rec.get("product", "")
    go_terms = go_ann.get(gene, [])
    names = go_term_names([g[0] for g in go_terms])

    ann_out = f"{gene}/1_homologs/pombase_annotation.tsv"
    with open(ann_out, "w") as fh:
        fh.write("gene\tproduct\tgo_id\tgo_term\taspect\tqualifier\t"
                 "evidence\treference\twith_from\n")
        if not go_terms:
            fh.write(f"{gene}\t{product}\t\t\t\t\t\t\t\n")
        for go_id, qualifier, evidence, reference, with_from, aspect in go_terms:
            fh.write(f"{gene}\t{product}\t{go_id}\t{names.get(go_id, '')}\t"
                     f"{aspect}\t{qualifier}\t{evidence}\t{reference}\t{with_from}\n")

    print(f"{gene}: {len(rows)} homologs -> {out}; "
          f"{len(go_terms)} GO terms -> {ann_out}")


if __name__ == "__main__":
    main()
