# Unstudied Genes — Crick 2026

A reproducible bioinformatics workflow characterising
*Schizosaccharomyces pombe* "priority unstudied genes".

## Target genes

| Gene | UniProt | Putative function |
|---|---|---|
| SPBC115.03 | O42896 | GFO/Idh/MocA oxidoreductase, NAD(P)-dependent sugar dehydrogenase |
| SPAPB1A10.12c | Q9HDX8 | D-arabinono-1,4-lactone oxidase (ALO), FAD-dependent, erythroascorbate biosynthesis |
| SPCC1494.08c | O60082 | EEIG family member (human FAM102A/B ortholog), cortical variant C2-domain protein |

## Configuration (add genes / anchors here only)

| File | Purpose |
|---|---|
| `GOI.tsv` | Gene list + UniProt accession + anchors (reference enzymes) |
| `labels.tsv` | Scatter-plot display names (accession → name) |
| `goi.py` | Config reader: `load_goi()` / `accession()` / `anchors()` / `short_names()` |

- Add a new gene = add one row to `GOI.tsv`.
- Add an anchor = append a UniProt ID to its `anchors` column. Sequence,
  organism and gene name are fetched from UniProt automatically.

## Pipeline (01–28)

All scripts run from the repo root; outputs land in `{gene}/<stage>/`.

### Part 1 — Homologs (`1_homologs/`)

| Step | Script | What it does |
|---|---|---|
| 01 | `01_setup_oma_folders.py` | Create the OMA folder + print download steps |
| 02 | `02_download_panther_family.py` | Download the GOI's PANTHER family, auto-discovered from UniProt |
| 03 | `03_fetch_pombase_homologs.py` | Fetch PomBase homologs |
| 04 | `04_screen_focused_genes.py` | Screen → focused list (+ anchors) + annotations. The focused list carries a `pmid` column: read those papers, then fill in `literature_curation.tsv` |
| 05 | `05_fetch_focused_families.py` | Fetch the PANTHER family of every focused gene |
| 06 | `06_fetch_sequences.sh` | Fetch sequences from UniProt |
| 07 | `07_pairwise_percent_id.py` | Pairwise % identity |
| 08 | `08_highlight_literature_residues.py` | Highlight literature residues in an MSA, with ±3 position correction |

### Part 2 — Phylogeny & conservation (`2_phylogeny/`)

| Step | Script | What it does |
|---|---|---|
| 09 | `09_collect_panther_families.py` | Concatenate PANTHER families (full set for ConSurf, filtered set for the tree) |
| 10 | `10_align_panther_families.sh` | mafft --auto (aligns both sets) |
| 11 | `11_trim_panther_alignment.sh` | clipkit trim (trims only the filtered set; the ConSurf set stays untrimmed) |
| 12 | `12_build_panther_tree.sh` | IQ-TREE (UFboot + SH-aLRT) |
| 13 | `13_render_tree_ben_style.py` | Render kingdom-coloured tree SVG |
| 14 | `14_conservation.py` | Conservation: local JSD, or prints ConSurf website upload instructions |
| 15 | `15_parse_consurf.py` | Parse ConSurf grades → `consurf_scores.tsv` |
| 16 | `16_candidate_residues.py` | Merge conservation + annotation + literature → key-residue table |
| 17 | `17_chimerax_script.py` | Annotate key residues on the ConSurf structure (ChimeraX .cxc) |

### Part 3 — Structure (`3_structure/`)

| Step | Script | What it does |
|---|---|---|
| 18 | `18_download_alphafold.sh` | Download AlphaFold PDBs |
| 19 | `19_plddt_summary.py` | pLDDT confidence summary |
| 20 | `20_structural_alignment.sh` | Foldseek TM-scores |
| 21 | `21_plot_tm_vs_identity.py` | TM-score vs %identity scatter (one per gene) |
| 22 | `22_domain_table.py` | Structural-domain table (TED + CATH + InterPro merged) |

### Part 4 — Pocket screening (`4_pocket_screening/`)

| Step | Script | What it does |
|---|---|---|
| 23 | `23_define_catalytic_pocket.py` | Ground-truth pocket (catalytic-residue radius method) |
| 24 | `24_extract_p2rank_pocket.py` | P2Rank pocket |
| 25 | `25_build_drugclip_input.py` | DrugCLIP lmdb (run on Colab) |
| 26 | `26_name_ranked_results.py` | Name DrugCLIP ranked results (SMILES → names) |
| 27 | `27_generate_docking_substrates.py` | Docking substrate library (isomeric SMILES) |

### Part 5 — PPI (`5_ppi/`)

| Step | Script | What it does |
|---|---|---|
| 28 | `28_extract_ppi_interactors.py` | PPI interactor lists → AnGeLi enrichment |

## External / manual steps

Some steps happen outside the numbered scripts:

- **ConSurf** (step 14): upload the part-2 MSA to the ConSurf website; feed
  its `grades.txt` to step 15 and its scored PDB to step 17.
- **P2Rank** (step 24): run locally on the AlphaFold PDB.
- **DrugCLIP / Fpocket / docking** (steps 25–27): run on Colab (see
  `4_pocket_screening/*_colab_guide.md`).

## Repository layout

- `1_homologs/` … `5_ppi/`: the numbered scripts (repo root).
- `{gene}/1_homologs/` … `{gene}/5_ppi/`: per-gene outputs.
- `{gene}/OMA/` `{gene}/PANTHER/` `{gene}/alphafold/` `{gene}/p2rank/`:
  input data / shared structures.
- `00_install_tools.sh`: records every tool install.
- `tree_processing/`: legacy tree-conversion utilities.

Per-gene results and large regenerable data (OMA/PANTHER MSAs, AlphaFold
PDBs, IQ-TREE outputs) are **not** committed; rerun the pipeline to
reproduce them.
