# DrugCLIP substrate screening — Colab guide

Score a library of candidate substrates against the two GOI structures with
DrugCLIP (contrastive protein-molecule virtual screening, NeurIPS 2023). The GPU
step runs in Google Colab (free T4 GPU); the input is built by
`build_drugclip_input.py` (this repo).

## 0. What you need in Colab

Upload these four files to Colab's working directory (`/content/`):

- `O42896.pdb` — SPBC115.03 AlphaFold structure (`SPBC115.03/alphafold/O42896.pdb`)
- `Q9HDX8.pdb` — SPAPB1A10.12c AlphaFold structure (`SPAPB1A10.12c/alphafold/Q9HDX8.pdb`)
- `build_drugclip_input.py` — builds the input LMDbs (this repo)
- `checkpoint_best.pt` — DrugCLIP trained weights, from the Google Drive link in
  the repo README (`https://github.com/bowen-gao/DrugCLIP`)

## 1. Candidate substrates

`drugclip_substrates.tsv` lists 16 candidates:
- SPBC115.03 (NADP+-dependent sugar dehydrogenase): D-xylose, L-arabinose,
  D-galactose, D-glucose, D-ribose, D-arabinose, scyllo-inositol, myo-inositol.
- SPAPB1A10.12c (FAD-dependent aldonolactone oxidase): D-arabinono-1,4-lactone,
  L-galactono-1,4-lactone, L-gulono-1,4-lactone, L-xylono-1,4-lactone,
  D-erythroascorbic acid, xylitol, sorbitol, glycerol.

SMILES are fetched automatically from PubChem by name inside
`build_drugclip_input.py` (no hand-written stereochemistry).

## 2. Colab steps (tested order)

### 2.1 Enable GPU
colab.research.google.com -> new notebook -> Runtime -> Change runtime type ->
Hardware accelerator -> T4 GPU.

### 2.2 Install dependencies
```python
# Use a recent rdkit -- DrugCLIP's README pins 2022.9.5, but that version is
# no longer published (old wheels removed). The SMILES/conformer API is stable.
!pip install rdkit lmdb biopandas selfies torch pandas numpy tqdm
```

### 2.3 Clone repo + download checkpoint
```python
!git clone https://github.com/bowen-gao/DrugCLIP
```
Download `checkpoint_best.pt` from the Google Drive folder linked in the README,
then **upload it to Colab** (it is not in the repo).

### 2.4 Build the input LMDbs
Upload `O42896.pdb`, `Q9HDX8.pdb` and `build_drugclip_input.py`, then:
```python
!python build_drugclip_input.py
```
Outputs:
- `mols.lmdb` — 16 substrates (SMILES -> 3D conformers -> Uni-Mol format)
- `O42896_pocket.lmdb`, `Q9HDX8_pocket.lmdb` — one pocket per GOI

### 2.5 Run retrieval (once per gene)
```bash
!cd DrugCLIP && python ./unimol/retrieval.py --user-dir ./unimol data \
  --valid-subset test --results-path ./results \
  --num-workers 8 --batch-size 8 \
  --task drugclip --loss in_batch_softmax --arch drugclip \
  --max-pocket-atoms 256 --fp16 --seed 1 \
  --path ../checkpoint_best.pt \
  --mol-path ../mols.lmdb --pocket-path ../O42896_pocket.lmdb --emb-dir ./emb
```
Run a second time with `--pocket-path ../Q9HDX8_pocket.lmdb` for SPAPB1A10.12c.
(The `data` positional and `--user-dir` must point at the cloned DrugCLIP dir.)

### 2.6 Parse results
The retrieval output ranks the ligands by binding score; the top-ranked
substrate is the predicted substrate for that GOI.

## 3. Gotchas (from the actual run)

- **rdkit**: use a recent version. The `2022.9.5` pin is stale and won't install
  on current Python.
- **PubChem SMILES**: request the `SMILES` property. The `CanonicalSMILES`
  property now returns `ConnectivitySMILES` (no stereochemistry), which breaks
  sugar 3D conformers.
- **checkpoint**: must be uploaded to Colab (and named `checkpoint_best.pt`),
  not just downloaded locally.
- **raw code**: DrugCLIP's README says "raw version" — expect small fixes; the
  lmdb keys must match what `unimol/retrieval.py` expects.
- **pocket**: uses the whole protein; if `--max-pocket-atoms 256` rejects it,
  subset the PDB to the step-13 candidate-residue active site.

## 4. Reproducibility

- `drugclip_substrates.tsv` — candidate substrate library (input)
- `build_drugclip_input.py` — builds `mols.lmdb` + pocket LMDbs (input prep)
- `drugclip_colab_guide.md` — the Colab steps above (GPU run)
