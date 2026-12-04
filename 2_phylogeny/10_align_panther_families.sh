#!/bin/bash
# Step 10: align the PANTHER-family fastas (mafft --auto): the filtered one for the tree
# and the complete one for ConSurf (kept UNTRIMMED).
#
# Input : <gene>/2_phylogeny/concatenated_families/concatenated_families.fasta      (filtered)
#         <gene>/2_phylogeny/concatenated_families_full/concatenated_families_full.fasta (complete)
# Output: concatenated_families/concatenated_families_aln.fasta          (aligned, filtered)
#         concatenated_families_full/concatenated_families_full_aln.fasta (aligned, complete, untrimmed)
#
# Usage: bash 10_align_panther_families.sh <gene>

set -e

gene=$1
tree_dir="${gene}/2_phylogeny/concatenated_families"
full_dir="${gene}/2_phylogeny/concatenated_families_full"
mkdir -p "${tree_dir}" "${full_dir}"

mafft --auto "${tree_dir}/concatenated_families.fasta"      > "${tree_dir}/concatenated_families_aln.fasta"
mafft --auto "${full_dir}/concatenated_families_full.fasta" > "${full_dir}/concatenated_families_full_aln.fasta"

echo "aligned -> ${tree_dir}/concatenated_families_aln.fasta and ${full_dir}/concatenated_families_full_aln.fasta"
