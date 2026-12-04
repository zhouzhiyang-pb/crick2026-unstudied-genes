#!/usr/bin/env python3
"""
Step 5: after step 04, download the PANTHER families of every focused gene (not just
the GOI), so the concatenated evolutionary tree covers all focused homologs.

For each focused accession we query UniProt for its PANTHER cross-reference
(the PTHR family id), collect the unique families, and download any that are
not already present under <gene>/PANTHER/<family>/.

Usage (from repo root):
  python3 05_fetch_focused_families.py <gene>

Output: <gene>/PANTHER/<family>/cluster.fasta and tree.tree (downloaded if
missing or empty).
"""

import json
import os
import sys
import time
import urllib.request

PANTHER_BASE = "https://data.pantherdb.org/PANTHER19.0/books"
UNIPROT = "https://rest.uniprot.org/uniprotkb"
UA = {"User-Agent": "Mozilla/5.0"}


def read_focused_accessions(gene):
    """Return the uniprot_ac column of <gene>/1_homologs/focused_list.tsv."""
    accessions = []
    with open(f"{gene}/1_homologs/focused_list.tsv") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        ac_idx = header.index("uniprot_ac")
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) > ac_idx and parts[ac_idx]:
                accessions.append(parts[ac_idx])
    return accessions


def batch_lookup(accessions):
    """UniProt batch lookup -> {accession: record}."""
    records = {}
    for i in range(0, len(accessions), 25):
        chunk = accessions[i:i + 25]
        url = (f"{UNIPROT}/accessions?accessions="
               + ",".join(chunk) + "&format=json")
        req = urllib.request.Request(url, headers=UA)
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                for rec in json.loads(r.read()).get("results", []):
                    records[rec["primaryAccession"]] = rec
        except Exception as e:  # noqa: BLE001
            print(f"  lookup failed for a batch: {e}")
        time.sleep(0.4)
    return records


def panther_families(record):
    """PANTHER family ids (PTHRxxxxx) from a UniProt record."""
    families = set()
    for xr in record.get("uniProtKBCrossReferences", []):
        if xr.get("database") == "PANTHER":
            fid = xr.get("id", "").split(":")[0]  # drop ":SFn" subfamily suffix
            if fid:
                families.add(fid)
    return families


def download_family(gene, family):
    """Download cluster.fasta + tree.tree for one family, if missing/empty."""
    outdir = f"{gene}/PANTHER/{family}"
    os.makedirs(outdir, exist_ok=True)
    for f in ["cluster.fasta", "tree.tree"]:
        out = f"{outdir}/{f}"
        if os.path.exists(out) and os.path.getsize(out) > 0:
            continue
        url = f"{PANTHER_BASE}/{family}/{f}"
        req = urllib.request.Request(url, headers=UA)
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                data = r.read()
            with open(out, "wb") as fh:
                fh.write(data)
        except Exception as e:  # noqa: BLE001
            print(f"  download failed for {family}/{f}: {e}")


def main():
    gene = sys.argv[1]
    accessions = read_focused_accessions(gene)
    records = batch_lookup(accessions)

    families = set()
    for ac in accessions:
        rec = records.get(ac)
        if rec:
            families |= panther_families(rec)

    print(f"{gene}: {len(accessions)} focused -> {len(families)} PANTHER families")
    for fam in sorted(families):
        download_family(gene, fam)
        print(f"  {fam}")


if __name__ == "__main__":
    main()
