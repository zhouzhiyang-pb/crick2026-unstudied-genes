#!/bin/bash
# Step 12: build the PANTHER-family tree (iqtree: auto model, UFboot + SH-aLRT).
#
# Input : <gene>/2_phylogeny/concatenated_families/concatenated_families_aln.fasta.clipkit
# Output: concatenated_families/concatenated_families_tree.treefile
#
# Usage: bash 12_build_panther_tree.sh <gene>

set -e

gene=$1
dir="${gene}/2_phylogeny/concatenated_families"
mkdir -p "${dir}"
aln="${dir}/concatenated_families_aln.fasta.clipkit"

iqtree -s "${aln}" -nt AUTO -bb 1000 -alrt 1000 \
    -pre "${dir}/concatenated_families_tree" -redo

echo "tree -> ${dir}/concatenated_families_tree.treefile"
