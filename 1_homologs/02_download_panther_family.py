#!/usr/bin/env python3
"""
Step 2: download the GOI's PANTHER family, auto-discovered from UniProt.

The PANTHER family id (PTHRxxxxx) is read from the GOI's UniProt
cross-references, so there is nothing to look up by hand. Downloads
cluster.fasta + attr.tab (step 04 reads cluster.fasta, step 09 reads both) and
tree.tree, into <gene>/PANTHER/<family>/.

Usage (from the repo root):
  python3 1_homologs/02_download_panther_family.py <gene>
"""

import argparse
import json
import os
import sys
import urllib.request

# goi.py lives at the repo root, one level above this folder.
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import goi

PANTHER_BASE = "https://data.pantherdb.org/PANTHER19.0/books"
UNIPROT = "https://rest.uniprot.org/uniprotkb"
UA = {"User-Agent": "Mozilla/5.0"}

FILES = ["cluster.fasta", "attr.tab", "tree.tree"]


def fetch_json(url):
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=60) as resp:
        return json.loads(resp.read().decode())


def panther_families(accession):
    """Return the set of PANTHER family ids (PTHRxxxxx) for an accession."""
    data = fetch_json(f"{UNIPROT}/{accession}.json")
    families = set()
    for xr in data.get("uniProtKBCrossReferences", []):
        if xr.get("database") == "PANTHER":
            fid = xr.get("id", "").split(":")[0]  # drop ":SFn" subfamily suffix
            if fid:
                families.add(fid)
    return families


def download_family(gene, family):
    outdir = os.path.join(gene, "PANTHER", family)
    os.makedirs(outdir, exist_ok=True)
    for f in FILES:
        out = os.path.join(outdir, f)
        if os.path.exists(out) and os.path.getsize(out) > 0:
            print(f"    {f}: already there")
            continue
        url = f"{PANTHER_BASE}/{family}/{f}"
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA),
                                        timeout=120) as r:
                data = r.read()
            with open(out, "wb") as fh:
                fh.write(data)
            print(f"    {f}: downloaded")
        except Exception as e:  # noqa: BLE001
            print(f"    {f}: failed ({e})")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("gene", choices=sorted(goi.load_goi()))
    args = ap.parse_args()
    gene = args.gene
    ac = goi.accession(gene)

    families = panther_families(ac)
    print(f"{gene} ({ac}): PANTHER families = {sorted(families)}")
    for fam in sorted(families):
        print(f"  downloading {fam} -> {gene}/PANTHER/{fam}/")
        download_family(gene, fam)


if __name__ == "__main__":
    main()
