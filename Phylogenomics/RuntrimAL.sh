#!/bin/bash

# Automated alignment trimming using trimAl.
#
# Usage:
#   Run this script in the directory containing
#   aligned orthogroup FASTA files (mafft_out/).
#
#   bash /path/to/RuntrimAL.sh
#
# Requirements:
#   trimAl v1.4 rev15
#
# Trimming method:
#   strictplus
#
# References:
#   Capella-Gutierrez S, Silla-Martinez JM,
#   and Gabaldon T (2009).
#   trimAl: a tool for automated alignment trimming
#   in large-scale phylogenetic analyses.
#   Bioinformatics 25: 1972-1973.
#
#   Hasegawa N, Matsubara S, Shiraishi A, Satake H,
#   and Kajihara H.
#   Phylogenomic inference of zooid miniaturization
#   during colonial evolution in stolidobranch ascidians.

set -euo pipefail
shopt -s nullglob

# User-defined settings
OUTPUT_DIR="trimal_out"

# Check software availability
if ! command -v trimal >/dev/null 2>&1; then
    echo "Error: trimAl was not found in PATH." >&2
    exit 1
fi

# Identify input files
files=(processed_*_mafft.fa)

if (( ${#files[@]} == 0 )); then
    echo "Error: No aligned FASTA files found." >&2
    exit 1
fi

# Prevent mixing results from different runs
if [[ -d "$OUTPUT_DIR" ]] && [[ -n "$(ls -A "$OUTPUT_DIR")" ]]; then
    echo "Error: Output directory is not empty." >&2
    exit 1
fi

mkdir -p "$OUTPUT_DIR"

echo "Input alignments: ${#files[@]}"
echo "Trimming method: strictplus"

# Trim each orthogroup alignment
for file in "${files[@]}"; do

    outputName="${file%.*}_trim.fa"

    echo "Trimming: $file"

    trimal \
        -in "$file" \
        -out "$OUTPUT_DIR/$outputName" \
        -fasta \
        -strictplus

done

echo "Trimming completed."
echo "Output directory: $OUTPUT_DIR"
