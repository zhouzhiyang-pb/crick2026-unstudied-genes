#!/usr/bin/env python3
"""Step 27: generate the expanded docking substrate library with isomeric (stereo) SMILES.

This supersedes drugclip_substrates.tsv for the AutoDock Vina screen (DrugCLIP
failed to discriminate small sugars/lactones, even with the P2Rank pocket).

Two sources are used, because PubChem cannot provide stereochemistry for some
isomers (it lumps them into one flat record and fuzzy-matches by name):
  - PubChem PUG REST ``SMILES`` (isomeric) for sugars / lactones / most polyols.
  - ChEBI OLS ``smiles_string`` for the inositol stereoisomers (all -> CID 892)
    and ribitol (-> xylitol CID 6912).

Output: 4_pocket_screening/docking_substrates.tsv
  columns: gene, name, isomeric_smiles, source, source_id

Usage (from repo root):
  python3 4_pocket_screening/27_generate_docking_substrates.py
"""

import json
import time
import urllib.parse
import urllib.request

UA = {"User-Agent": "Mozilla/5.0"}

# (gene, PubChem-searchable name)  -- sugars / lactones / polyols
PUB_CHEM = [
    # --- SPBC115.03: NAD(P) sugar dehydrogenase (GFO/Idh/MocA family) ---
    ("SPBC115.03", "D-xylose"),
    ("SPBC115.03", "L-arabinose"),
    ("SPBC115.03", "D-ribose"),
    ("SPBC115.03", "D-lyxose"),
    ("SPBC115.03", "D-glucose"),
    ("SPBC115.03", "D-galactose"),
    ("SPBC115.03", "D-mannose"),
    ("SPBC115.03", "D-talose"),
    ("SPBC115.03", "L-fucose"),
    ("SPBC115.03", "L-rhamnose"),
    ("SPBC115.03", "D-glucuronic acid"),
    ("SPBC115.03", "D-galacturonic acid"),
    ("SPBC115.03", "xylitol"),
    ("SPBC115.03", "sorbitol"),
    ("SPBC115.03", "glycerol"),
    # --- SPAPB1A10.12c: FAD aldonolactone oxidase (ALO / VAO family) ---
    ("SPAPB1A10.12c", "D-arabinono-1,4-lactone"),
    ("SPAPB1A10.12c", "L-arabinono-1,4-lactone"),
    ("SPAPB1A10.12c", "D-galactono-1,4-lactone"),
    ("SPAPB1A10.12c", "L-galactono-1,4-lactone"),
    ("SPAPB1A10.12c", "D-gulono-1,4-lactone"),
    ("SPAPB1A10.12c", "L-gulono-1,4-lactone"),
    ("SPAPB1A10.12c", "D-xylono-1,4-lactone"),
    ("SPAPB1A10.12c", "L-xylono-1,4-lactone"),
    ("SPAPB1A10.12c", "D-ribono-1,4-lactone"),
    ("SPAPB1A10.12c", "L-ribono-1,4-lactone"),
    ("SPAPB1A10.12c", "D-mannono-1,4-lactone"),
    ("SPAPB1A10.12c", "L-mannono-1,4-lactone"),
    ("SPAPB1A10.12c", "D-erythroascorbic acid"),
    ("SPAPB1A10.12c", "L-ascorbic acid"),
    ("SPAPB1A10.12c", "D-arabitol"),
    # --- shared controls / VAO alditol-oxidase substrates ---
    ("SPAPB1A10.12c", "xylitol"),
    ("SPAPB1A10.12c", "sorbitol"),
    ("SPAPB1A10.12c", "glycerol"),
    ("SPAPB1A10.12c", "D-glucose"),
    ("SPAPB1A10.12c", "D-galactose"),
]

# (gene, name, ChEBI ID)  -- things PubChem returns wrong (flat stereoisomers,
# or open-chain where the enzyme binds the ring/pyranose form)
CHEBI_ONLY = [
    # inositol stereoisomers (PubChem lumps all -> CID 892)
    ("SPBC115.03", "scyllo-inositol", "CHEBI:10642"),
    ("SPBC115.03", "myo-inositol", "CHEBI:17268"),
    ("SPBC115.03", "D-chiro-inositol", "CHEBI:27372"),
    ("SPBC115.03", "neo-inositol", "CHEBI:25492"),
    ("SPBC115.03", "muco-inositol", "CHEBI:27987"),
    ("SPBC115.03", "allo-inositol", "CHEBI:22357"),
    # pentitols (PubChem fuzzy-matches ribitol -> xylitol CID 6912)
    ("SPAPB1A10.12c", "ribitol", "CHEBI:15963"),
    # sugars PubChem returns open-chain; docking needs the pyranose ring form
    ("SPBC115.03", "L-xylose", "CHEBI:59275"),
    ("SPBC115.03", "D-arabinose", "CHEBI:46994"),
    ("SPBC115.03", "L-galactose", "CHEBI:37619"),
    ("SPBC115.03", "D-fucose", "CHEBI:2179"),
    ("SPAPB1A10.12c", "D-arabinose", "CHEBI:46994"),
]


def _get(url):
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=30) as r:
        return json.loads(r.read())


def pubchem_smiles(name):
    url = ("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
           f"{urllib.parse.quote(name)}/property/SMILES/JSON")
    props = _get(url)["PropertyTable"]["Properties"][0]
    return props.get("SMILES", ""), str(props.get("CID", ""))


def chebi_smiles(chebi_id):
    url = f"https://www.ebi.ac.uk/ols/api/ontologies/chebi/terms?obo_id={chebi_id}"
    term = _get(url)["_embedded"]["terms"][0]
    smi = term.get("annotation", {}).get("smiles_string", [""])[0]
    return smi, chebi_id


def main():
    rows = []
    missing = []

    for gene, name in PUB_CHEM:
        try:
            smi, cid = pubchem_smiles(name)
            src, sid = "pubchem", cid
        except Exception as e:  # noqa: BLE001
            smi, src, sid = "", "pubchem", ""
            print(f"NOT_FOUND  {gene}\t{name}\t{e}")
        if not smi:
            missing.append(name)
        rows.append((gene, name, smi, src, sid))
        time.sleep(0.3)

    for gene, name, chebi_id in CHEBI_ONLY:
        try:
            smi, sid = chebi_smiles(chebi_id)
            src = "chebi"
        except Exception as e:  # noqa: BLE001
            smi, src, sid = "", "chebi", chebi_id
            print(f"NOT_FOUND  {gene}\t{name}\t{e}")
        if not smi:
            missing.append(name)
        rows.append((gene, name, smi, src, sid))
        time.sleep(0.3)

    with open("4_pocket_screening/docking_substrates.tsv", "w") as fh:
        fh.write("gene\tname\tisomeric_smiles\tsource\tsource_id\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")

    print(f"wrote 4_pocket_screening/docking_substrates.tsv ({len(rows)} compounds)")
    print(f"missing SMILES: {missing if missing else 'none'}")


if __name__ == "__main__":
    main()
