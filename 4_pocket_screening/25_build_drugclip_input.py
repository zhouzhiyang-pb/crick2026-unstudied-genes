#!/usr/bin/env python3
"""
Step 25: build DrugCLIP input LMDbs (pocket.lmdb + mols.lmdb), run inside Colab.

Run AFTER cloning DrugCLIP and installing rdkit / lmdb / biopandas.
Adapted from DrugCLIP's py_scripts/write_dude_multi.py (read_pdb,
gen_conformation, convert_2Dmol_to_data, write_lmdb).

NOTE: this is a starting skeleton -- the exact lmdb keys must match what
unimol/retrieval.py expects, so verify against that file if retrieval errors.
"""

import json
import os
import pickle
import urllib.parse
import urllib.request

import lmdb
import numpy as np
from biopandas.pdb import PandasPdb
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")


# ---------------------------------------------------------------------------
# Molecules: SMILES -> 3D conformers -> dict (same keys as write_dude_multi.py)
# ---------------------------------------------------------------------------

def gen_conformation(mol, num_conf=20):
    """Generate 3D conformers and MMFF-optimise them. Return mol or None."""
    try:
        mol = Chem.AddHs(mol)
        AllChem.EmbedMultipleConfs(mol, numConfs=num_conf, pruneRmsThresh=1,
                                   maxAttempts=10000, useRandomCoords=False)
        try:
            AllChem.MMFFOptimizeMoleculeConfs(mol)
        except Exception:
            pass
        mol = Chem.RemoveHs(mol)
    except Exception:
        return None
    if mol.GetNumConformers() == 0:
        return None
    return mol


def mol_to_data(smi):
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return None
    mol = gen_conformation(mol)
    if mol is None:
        return None
    # DrugCLIP retrieval reads these exact keys (unimol/data/affinity_dataset.py):
    #   "atoms"       = atom types (element symbols)
    #   "coordinates" = list of conformers, each an Nx3 numpy array
    coordinates = [np.array(mol.GetConformer(i).GetPositions())
                   for i in range(mol.GetNumConformers())]
    atoms = [a.GetSymbol() for a in mol.GetAtoms()]
    return {"atoms": atoms, "coordinates": coordinates, "smi": smi, "mol": mol}


# ---------------------------------------------------------------------------
# Pocket: PDB -> dict (same keys as write_dude_multi.py read_pdb)
# ---------------------------------------------------------------------------

def read_pdb(path):
    pdb = PandasPdb().read_pdb(path)
    df = pdb.df["ATOM"]
    # DrugCLIP pocket lmdb reads: "pocket_atoms", "pocket_coordinates", "pocket".
    return {
        "pocket_atoms": list(df["atom_name"]),
        "pocket_coordinates": np.array(df[["x_coord", "y_coord", "z_coord"]]),
        "pocket": os.path.splitext(os.path.basename(path))[0],
    }


def write_lmdb(items, save_path):
    env = lmdb.open(save_path, subdir=False, lock=False, readahead=False,
                    meminit=False, map_size=1099511627776)
    with env.begin(write=True) as txn:
        for i, item in enumerate(items):
            txn.put(str(i).encode("ascii"), pickle.dumps(item))
    env.close()


# ---------------------------------------------------------------------------
# Fetch SMILES from PubChem by name (avoids hand-writing sugar stereochemistry)
# ---------------------------------------------------------------------------

def pubchem_smiles(name):
    # "CanonicalSMILES" now returns "ConnectivitySMILES" (no stereochemistry),
    # so request "SMILES" instead, which returns the stereochemical SMILES we
    # need for correct sugar 3D conformers.
    url = ("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
           + urllib.parse.quote(name) + "/property/SMILES/JSON")
    with urllib.request.urlopen(url, timeout=30) as resp:
        data = json.loads(resp.read().decode())
    return data["PropertyTable"]["Properties"][0]["SMILES"]


if __name__ == "__main__":
    import json

    # 1. Candidate substrates (names) -> fetch SMILES -> mols.lmdb
    substrate_names = [
        "D-xylose", "L-arabinose", "D-galactose", "D-glucose",
        "D-ribose", "D-arabinose", "scyllo-inositol", "myo-inositol",
        "D-arabinono-1,4-lactone", "L-galactono-1,4-lactone",
        "L-gulono-1,4-lactone", "L-xylono-1,4-lactone",
        "D-erythroascorbic acid", "xylitol", "sorbitol", "glycerol",
    ]
    mols = []
    for name in substrate_names:
        try:
            smi = pubchem_smiles(name)
            data = mol_to_data(smi)
            if data:
                mols.append(data)
                print(f"  {name}: OK")
            else:
                print(f"  {name}: conformer generation failed")
        except Exception as e:
            print(f"  {name}: {e}")
    write_lmdb(mols, "mols.lmdb")
    print(f"wrote mols.lmdb ({len(mols)} molecules)")

    # 2. Pocket: prefer a defined pocket (P2Rank pocket1, then the catalytic
    #    pocket), and only fall back to the whole structure. The whole protein
    #    gave a non-discriminating DrugCLIP result, so a real pocket matters.
    # GOI UniProt accessions (see GOI.tsv); this runs in Colab without goi.py,
    # so the accessions are listed here.
    for acc in ["O42896", "Q9HDX8"]:
        for pocket_pdb in (f"{acc}_p2rank_pocket.pdb", f"{acc}_pocket.pdb", f"{acc}.pdb"):
            if os.path.exists(pocket_pdb):
                pocket = read_pdb(pocket_pdb)
                write_lmdb([pocket], f"{acc}_pocket.lmdb")
                print(f"wrote {acc}_pocket.lmdb (from {pocket_pdb})")
                break
