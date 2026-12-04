# Fpocket + SBDD pocket detection — Colab guide (official DrugCLIP pipeline)

Detect the binding pocket with the official DrugCLIP "Pocket-Detection-of-DTWG"
method: **Fpocket** (geometric, 10 Å) then **SBDD refinement** (MolCRAFT generates
a ligand, which is relaxed and used to shrink the pocket to 6 Å).

Runs in Google Colab: Fpocket on CPU, SBDD (MolCRAFT) on the T4 GPU.

## 0. Two stages, very different cost

| Stage | Tool | Cost |
|---|---|---|
| 1. Fpocket | fpocket | CPU, minutes |
| 2. SBDD refine | MolCRAFT (generative) | GPU, heavier setup + checkpoint |

You can run **stage 1 alone** first (gives a rough 10 Å pocket); stage 2 refines
it to 6 Å.

## 1. Colab steps

### 1.1 Enable GPU
Runtime -> Change runtime type -> T4 GPU.

### 1.2 Clone the official repo
```python
!git clone https://github.com/THU-ATOM/Pocket-Detection-of-DTWG.git
```

### 1.3 Install Fpocket
```python
!pip install fpocket          # or: conda install -c bioconda fpocket
```

### 1.4 Run Fpocket (stage 1)
```python
!cd Pocket-Detection-of-DTWG && python ./SBDD_AUG/fpocket.py <input.pdb> <out_dir>
```
This produces a 10 Å pocket (the README notes it may not be accurate enough
alone, hence the SBDD refinement).

### 1.5 SBDD refinement (stage 2, GPU)
1. Follow the MolCRAFT repo (https://github.com/AlgoMole/MolCRAFT) to install the
   SBDD model (the fork is under `./SBDD_AUG/sbdd`).
2. Download the trained checkpoint from the Google Drive link in the README and
   put it in `./SBDD_AUG/sbdd/checkpoints`.
3. Run the SBDD model to generate a ligand in the 10 Å pocket, then:
```python
!cd Pocket-Detection-of-DTWG && python ./SBDD_AUG/relax.py ...
!cd Pocket-Detection-of-DTWG && python ./SBDD_AUG/extract_pocket.py ...
```
The final output is a **6 Å pocket** refined around the generated ligand.

## 2. Gotchas

- Stage 2 (MolCRAFT SBDD) is a full generative model: needs the checkpoint,
  GPU, and the MolCRAFT environment. It is the heaviest step of the whole
  pocket-detection workflow.
- Fpocket alone gives only ~10 Å pockets; the README says ~half are not precise
  enough for DrugCLIP — that is why the SBDD refinement exists.
- Cross-check the final pocket against our P2Rank pocket and the catalytic
  pocket (`define_catalytic_pocket.py`), which we already validated.

## 3. Our local results (for cross-checking)

- P2Rank `pocket1` already matches the catalytic residues (Lys99 / FAD-His 61).
- `define_catalytic_pocket.py` produces a core-catalytic-centred pocket.
- Compare the Fpocket+SBDD pocket against both before generating DrugCLIP's
  `pocket.lmdb`.
