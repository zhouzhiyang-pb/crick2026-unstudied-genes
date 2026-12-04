#!/bin/bash
# Step 11: trim the FILTERED PANTHER alignment (clipkit, gappy mode, 10% gap threshold).
# The complete (ConSurf) alignment is left untrimmed.
#
# Input : <gene>/2_phylogeny/concatenated_families/concatenated_families_aln.fasta
# Output: concatenated_families_aln.fasta.clipkit
#
# Usage: bash 11_trim_panther_alignment.sh <gene>

set -e

gene=$1
aln="${gene}/2_phylogeny/concatenated_families/concatenated_families_aln.fasta"
mkdir -p "$(dirname "${aln}")"

clipkit "${aln}" -m gappy -g 0.1 -l

echo "trimmed -> ${aln}.clipkit"
