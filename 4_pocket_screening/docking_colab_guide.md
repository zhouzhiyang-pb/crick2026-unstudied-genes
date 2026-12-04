# AutoDock Vina Docking — Colab Guide (Virtual Substrate Screen)

DrugCLIP (scheme 1) failed to discriminate small sugars/lactones, so we switch
to **physics-based docking**: dock every substrate in `docking_substrates.tsv`
(47 compounds) into each gene's P2Rank pocket and rank by **binding energy
(kcal/mol)**. More negative = stronger binding = more likely the real substrate.

## Inputs (upload to the Colab file area first)

| File | Purpose |
|---|---|
| `docking_substrates.tsv` | 47 substrates + stereo SMILES (all ring forms, no open-chain) |

The receptor PDBs are downloaded directly in Step 2 — no need to upload them.

## Pocket centres (P2Rank pocket1, pre-computed)

```python
POCKETS = {
    "O42896": {"center": (-2.7268, -10.2664, -1.1777), "gene": "SPBC115.03"},
    "Q9HDX8": {"center": (2.1024, 5.1710, -1.9731), "gene": "SPAPB1A10.12c"},
}
```

## Step 1 — Install tools

```bash
!apt-get install -y autodock-vina openbabel
!pip install -q meeko gemmi
# rdkit is pre-installed in Colab; if not, run: !pip install rdkit
```

## Step 2 — Receptor prep (protein only: add H + Gasteiger charges)

Download the AlphaFold structures (protein-only, no cofactor/hetero atoms).

```bash
# download the AlphaFold PDBs (latest version, v6)
!curl -s -A "Mozilla/5.0" -o O42896.pdb https://alphafold.ebi.ac.uk/files/AF-O42896-F1-model_v6.pdb
!curl -s -A "Mozilla/5.0" -o Q9HDX8.pdb https://alphafold.ebi.ac.uk/files/AF-Q9HDX8-F1-model_v6.pdb
```

obabel cannot convert the protein PDB directly (its bond perception fails to
kekulize the aromatic residues and it writes an **empty** PDBQT, so Vina would
dock into an empty receptor with affinity 0). Instead, add hydrogens with RDKit
(which perceives bonds correctly) and write an SDF, then let obabel convert the
SDF (bonds already present, no re-perception):

```python
from rdkit import Chem

for acc in ["O42896", "Q9HDX8"]:
    mol = Chem.MolFromPDBFile(f"{acc}.pdb", removeHs=False)
    mol = Chem.AddHs(mol)
    w = Chem.SDWriter(f"{acc}_h.sdf")
    w.write(mol)
    w.close()
    print(acc, "atoms with H:", mol.GetNumAtoms())
```

```bash
# obabel: SDF (has bonds) -> PDBQT (Gasteiger charges)
!obabel O42896_h.sdf -O O42896.pdbqt --partialcharge gasteiger
!obabel Q9HDX8_h.sdf -O Q9HDX8.pdbqt --partialcharge gasteiger

# verify NOT empty (should be tens of KB, not 0)
!wc -c O42896.pdbqt Q9HDX8.pdbqt
```

> **Important caveat**: the active site is a *merged cofactor + substrate cavity*,
> and this apo receptor has no cofactor, so a substrate MAY dock into the cofactor
> site instead of the substrate site. Do NOT trust the ranking blindly — after
> docking, **visualise the top pose (Step 6)** to confirm it sits in the substrate
> pocket (next to the catalytic residues), not the deep cofactor pocket. If poses
> land in the cofactor site, re-centre/shrink the box onto the substrate side.

## Step 3 — Ligand prep (SMILES -> 3D -> PDBQT)

RDKit generates a 3D conformer; Meeko converts it to Vina PDBQT (Meeko sets the
protonation state and charges automatically):

```python
import csv, os
from rdkit import Chem
from rdkit.Chem import AllChem

os.makedirs("lig_sdf", exist_ok=True)
os.makedirs("lig_pdbqt", exist_ok=True)

rows = list(csv.DictReader(open("docking_substrates.tsv"), delimiter="\t"))
meta = {}  # ligand id -> (gene, name)
for i, r in enumerate(rows):
    mol = Chem.MolFromSmiles(r["isomeric_smiles"])
    if mol is None:
        print("PARSE FAIL", r["name"]); continue
    mol = Chem.AddHs(mol)
    if AllChem.EmbedMolecule(mol, AllChem.ETKDGv3()) != 0:
        print("EMBED FAIL", r["name"]); continue
    AllChem.MMFFOptimizeMolecule(mol)
    lig_id = f"lig{i:03d}"
    meta[lig_id] = (r["gene"], r["name"])
    Chem.MolToMolFile(mol, f"lig_sdf/{lig_id}.sdf")

with open("ligands.tsv", "w") as fh:
    fh.write("ligand_id\tgene\tname\n")
    for k, (g, n) in meta.items():
        fh.write(f"{k}\t{g}\t{n}\n")
print("prepared", len(meta), "ligands")
```

```python
import glob, os
from meeko import MoleculePreparation, PDBQTWriterLegacy
from rdkit import Chem

os.makedirs("lig_pdbqt", exist_ok=True)
for f in sorted(glob.glob("lig_sdf/*.sdf")):
    name = os.path.basename(f)[:-4]
    mol = Chem.MolFromMolFile(f)
    if mol is None:
        print("READ FAIL", name); continue
    prep = MoleculePreparation()
    for setup in prep.prepare(mol):
        pdbqt = PDBQTWriterLegacy.write_string(setup)[0]
        open(f"lig_pdbqt/{name}.pdbqt", "w").write(pdbqt)
    print("prepared", name)
print("done:", len(glob.glob("lig_pdbqt/*.pdbqt")), "pdbqt files")
```

## Step 4 — Dock (each ligand into its gene's pocket)

Box is a 22 Å cube (generous for a small sugar/lactone; tune `SIZE`).
`EXHAUSTIVENESS=16` balances speed vs accuracy:

```python
import subprocess, csv, os

POCKETS = {
    "O42896": {"center": (-2.7268, -10.2664, -1.1777), "gene": "SPBC115.03"},
    "Q9HDX8": {"center": (2.1024, 5.1710, -1.9731), "gene": "SPAPB1A10.12c"},
}
SIZE, EXH = 22, 16

os.makedirs("dock_out", exist_ok=True)
ligs = list(csv.DictReader(open("ligands.tsv"), delimiter="\t"))
for lig in ligs:
    lig_id, gene = lig["ligand_id"], lig["gene"]
    acc = next(a for a, p in POCKETS.items() if p["gene"] == gene)
    cx, cy, cz = POCKETS[acc]["center"]
    out = f"dock_out/{lig_id}.pdbqt"
    cmd = [
        "vina", "--receptor", f"{acc}.pdbqt", "--ligand", f"lig_pdbqt/{lig_id}.pdbqt",
        "--center_x", str(cx), "--center_y", str(cy), "--center_z", str(cz),
        "--size_x", str(SIZE), "--size_y", str(SIZE), "--size_z", str(SIZE),
        "--exhaustiveness", str(EXH), "--num_modes", "9", "--out", out,
    ]
    subprocess.run(cmd, capture_output=True)
print("done")
```

## Step 5 — Parse energies and rank per gene

```python
import re, csv

def best_energy(pdbqt_path):
    for line in open(pdbqt_path):
        if line.startswith("VINA RESULT"):
            m = re.search(r"(-?\d+\.\d+)", line)
            if m:
                return float(m.group(1))
    return None

ligs = list(csv.DictReader(open("ligands.tsv"), delimiter="\t"))
results = []
for lig in ligs:
    e = best_energy(f"dock_out/{lig['ligand_id']}.pdbqt")
    if e is not None:
        results.append((lig["gene"], lig["name"], e))

for gene in ["SPBC115.03", "SPAPB1A10.12c"]:
    rows = sorted([r for r in results if r[0] == gene], key=lambda x: x[2])
    print(f"\n=== {gene} (lower energy = more likely substrate) ===")
    for g, name, e in rows:
        print(f"  {e:7.2f}  {name}")

with open("docking_ranking.tsv", "w") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["gene", "name", "vina_energy_kcal_mol"])
    w.writerows(sorted(results, key=lambda x: x[2]))
print("\nwrote docking_ranking.tsv")
```

## Step 6 — Visualise the top pose (verify substrate vs cofactor site)

The #1 ranked ligand's best pose is the first MODEL in its `dock_out/*.pdbqt`.
Convert it to PDB and view it with the receptor:

```bash
# replace lig000 with the actual top ligand id (from the ranking above)
!obabel dock_out/lig000.pdbqt -O top_pose.pdb -m
```

Then download `top_pose.pdb` and open it together with the receptor
(`O42896.pdb` / `Q9HDX8.pdb`) in ChimeraX or PyMOL. Check the ligand sits next to
the **catalytic residues** (SPBC115.03: Lys99/Asp188/Tyr198; ALO: His61), i.e. in
the substrate pocket — not buried in the deep cofactor pocket. If it is in the
cofactor site, re-centre/shrink the docking box onto the substrate side and re-run.

## How to read the results

- **More negative** (smaller) energy = stronger binding = more likely substrate.
- Expected: SPBC115.03 → **scyllo-inositol / D-xylose** rank high; ALO →
  **D-arabinono-1,4-lactone / L-galactono-1,4-lactone** rank high.
- Confirm the top pose is in the substrate site (Step 6) before trusting the rank.
- If the ranking looks off, enlarge `SIZE` or re-run with `--exhaustiveness 32`.

## Tunable parameters

| Parameter | Default | Notes |
|---|---|---|
| `SIZE` | 22 | box edge length (Å); too small misses the pocket, too large adds noise |
| `EXHAUSTIVENESS` | 16 | search thoroughness; 32/64 more accurate but slower |
| `--num_modes` | 9 | number of poses output; only the first mode's energy is used |
