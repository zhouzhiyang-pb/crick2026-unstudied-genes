#!/usr/bin/env python3
"""
Step 22: build a per-gene structural-domain table by merging three sources.

For each gene, the table has one row per TED structural domain (the "Domains"
tab of the AlphaFold DB). Each row is annotated with:

  - TED       (AlphaFold DB /api/domains/)  -> domain number, boundaries,
                                                residue count, qscore, pLDDT,
                                                CATH superfamily code.
  - CATH      (cathdb.info REST API)        -> human-readable family name for
                                                the CATH code, e.g.
                                                3.40.50.720 -> "NAD(P)-binding
                                                Rossmann-like Domain".
  - InterPro  (ebi.ac.uk interpro API)      -> sequence-domain names matched to
                                                each TED domain by >=50% residue
                                                overlap.

Output (per gene): <gene>/3_structure/domain_table.tsv
  columns: domain, boundary, cath_family, residues, qscore, plddt, interpro

Usage (from the repo root):
  python3 3_structure/22_domain_table.py
"""

import csv
import json
import os
import sys
import time
import urllib.error
import urllib.request

# goi.py lives at the repo root, one level above this folder.
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import goi

TED_API = "https://alphafold.ebi.ac.uk/api/domains/{accession}"
INTERPRO_API = ("https://www.ebi.ac.uk/interpro/api/entry/interpro/protein/uniprot/"
                "{accession}/?page_size=200")
# CATH API pins a version so the pipeline is reproducible; fall back to the raw
# code if the name lookup fails.
CATH_API = "https://www.cathdb.info/version/v4_3_0/api/rest/superfamily/{code}"

HEADERS = {"User-Agent": "Mozilla/5.0"}

_cath_cache = {}


def fetch_json(url):
    """Return the parsed JSON from a GET request with a browser User-Agent."""
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=30) as resp:
        return json.loads(resp.read().decode())


def fetch_ted(accession):
    """Return a list of dicts, one per TED domain (multi-segment merged)."""
    data = fetch_json(TED_API.format(accession=accession))
    domains = []
    for ann in data.get("annotations", []):
        segs = ann.get("segments", [])
        boundaries = sorted((int(s["af_start"]), int(s["af_end"])) for s in segs)
        domains.append({
            "no": ann.get("ted_domain_no"),
            "cath_code": ann.get("cath_label", ""),
            "nres": ann.get("nres_domain"),
            "qscore": ann.get("qscore"),
            "plddt": ann.get("plddt"),
            "boundaries": boundaries,
        })
    return domains


def fetch_cath_name(code):
    """Human-readable CATH family name for a superfamily code (cached)."""
    if not code:
        return ""
    if code in _cath_cache:
        return _cath_cache[code]
    name = ""
    try:
        data = fetch_json(CATH_API.format(code=code))
        name = data.get("data", {}).get("classification_name") or ""
    except (urllib.error.URLError, ValueError, KeyError):
        pass  # keep the code only
    _cath_cache[code] = name
    time.sleep(0.2)  # be gentle to the API
    return name


def fetch_interpro(accession):
    """Return a list of (name, start, end) sequence-domain entries."""
    data = fetch_json(INTERPRO_API.format(accession=accession))
    entries = []
    for r in data.get("results", []):
        name = r["metadata"].get("name", "")
        locs = set()
        for p in r.get("proteins", []):
            for epl in p.get("entry_protein_locations", []):
                for frag in epl.get("fragments", []):
                    start, end = frag.get("start"), frag.get("end")
                    if start is not None and end is not None:
                        locs.add((int(start), int(end)))
        for start, end in sorted(locs):
            entries.append((name, start, end))
    return entries


def overlap_len(a_start, a_end, b_start, b_end):
    return max(0, min(a_end, b_end) - max(a_start, b_start) + 1)


def match_interpro(domains, interpro_entries):
    """Attach InterPro names to each TED domain by >=50% entry overlap."""
    matched = {i: [] for i in range(len(domains))}
    for name, s, e in interpro_entries:
        entry_len = e - s + 1
        for i, d in enumerate(domains):
            ov = sum(overlap_len(s, e, bs, be) for bs, be in d["boundaries"])
            if ov / entry_len >= 0.5:
                matched[i].append(name)
    return matched


def fmt(x):
    """Format a numeric field to one decimal, or blank if absent."""
    return f"{x:.1f}" if isinstance(x, (int, float)) else ""


def main():
    for gene, accession in goi.load_goi().items():
        domains = fetch_ted(accession)
        interpro_entries = fetch_interpro(accession)
        matched = match_interpro(domains, interpro_entries)

        out_dir = os.path.join(gene, "3_structure")
        os.makedirs(out_dir, exist_ok=True)
        out = os.path.join(out_dir, "domain_table.tsv")

        with open(out, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["domain", "boundary", "cath_family", "residues",
                        "qscore", "plddt", "interpro"])
            for i, d in enumerate(domains):
                boundary = ";".join(f"{s}-{e}" for s, e in d["boundaries"])
                name = fetch_cath_name(d["cath_code"])
                cath_family = f"{d['cath_code']} {name}".strip()
                interpro = ";".join(dict.fromkeys(matched[i]))  # dedupe, keep order
                w.writerow([
                    f"Domain {d['no']}",
                    boundary,
                    cath_family,
                    d["nres"],
                    fmt(d["qscore"]),
                    fmt(d["plddt"]),
                    interpro,
                ])
        print(f"wrote {out} ({len(domains)} domains)")
        time.sleep(0.5)  # be gentle to the APIs


if __name__ == "__main__":
    main()
