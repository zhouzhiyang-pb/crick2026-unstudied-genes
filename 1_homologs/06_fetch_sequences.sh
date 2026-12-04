#!/bin/bash
# Step 6: download sequences for the focused genes from UniProt.
#
# Input:  <GENE>/1_homologs/focused_list.tsv  (tab-separated; uniprot_ac is column 2)
# Output: <GENE>/1_homologs/focused_sequences.fasta  (unaligned; one
#         FASTA record per focused accession, header ">accession")

set -e

fetch_gene () {
    local gene=$1
    local input="${gene}/1_homologs/focused_list.tsv"
    local output="${gene}/1_homologs/focused_sequences.fasta"

    if [ ! -f "$input" ]; then
        echo "missing input file: $input"
        exit 1
    fi

    mkdir -p "${gene}/1_homologs"
    : > "$output"

    # uniprot_ac is column 2 of focused_list.tsv; skip the header row.
    awk -F'\t' 'NR > 1 && $2 != "" {print $2}' "$input" | while read -r accession; do
        echo ">${accession}" >> "$output"
        curl -sL --max-time 60 "https://rest.uniprot.org/uniprotkb/${accession}.fasta" \
            | grep -v '^>' >> "$output"
    done

    echo "wrote $output"
}

if [ "$#" -ne 1 ]; then
    echo "usage: bash 06_fetch_sequences.sh <gene>   (see GOI.tsv)"
    exit 1
fi
fetch_gene "$1"
