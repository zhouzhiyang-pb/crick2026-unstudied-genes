#!/bin/bash
# Step 20: structural alignment of every focused structure against the GOI,
# reporting TM-scores (Foldseek).
#
# Input : <gene>/alphafold/*.pdb   (from step 18)
# Output: <gene>/3_structure/tm_scores.tsv     (query, target, TM-score per pair)
#
# Requires: foldseek (installed in step 05, into the bioinfo env).

set -e

if ! command -v foldseek >/dev/null 2>&1; then
    echo "foldseek not found -- install it first (step 05): conda install -n bioinfo foldseek -c bioconda"
    exit 1
fi

if [ "$#" -ne 1 ]; then
    echo "usage: bash 3_structure/20_structural_alignment.sh <gene>   (see GOI.tsv)"
    exit 1
fi
gene="$1"

fasta="${gene}/1_homologs/focused_sequences.fasta"
alpha_dir="${gene}/alphafold"
out_dir="${gene}/3_structure"
[ -f "$fasta" ] || { echo "missing input: $fasta"; exit 1; }
[ -d "$alpha_dir" ] || { echo "missing directory: $alpha_dir (run step 16 first)"; exit 1; }

# GOI UniProt accession from GOI.tsv.
goi_ac=$(grep "^${gene}" GOI.tsv | cut -f2)
[ -n "$goi_ac" ] || { echo "gene not found in GOI.tsv: $gene"; exit 1; }
goi_pdb="${alpha_dir}/${goi_ac}.pdb"

if [ ! -f "$goi_pdb" ]; then
    echo "missing GOI structure: $goi_pdb"
    exit 1
fi

mkdir -p "$out_dir"
out="${out_dir}/tm_scores.tsv"
tmp="${out_dir}/foldseek_tmp"
mkdir -p "$tmp"

# Search the GOI against every focused structure and keep the TM-score.
foldseek easy-search "$goi_pdb" "$alpha_dir" "$out" "$tmp" \
    --format-output query,target,alntmscore

# Foldseek leaves intermediate database files in the temp dir; remove them.
rm -rf "$tmp"

echo "$gene: wrote $out"
