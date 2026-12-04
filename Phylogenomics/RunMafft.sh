#!/bin/bash

# Multiple sequence alignment using MAFFT.
#
# Usage:
#   Run this script in the directory containing
#   processed orthogroup FASTA files.
#
#   bash /path/to/RunMafft.sh
#
# Requirements:
#   MAFFT v7.520
#
# Alignment method:
#   E-INS-i
#
# References:
#   Katoh K, Standley DM (2013).
#   MAFFT multiple sequence alignment software version 7:
#   improvements in performance and usability.
#   Molecular Biology and Evolution 30: 772-780.
#
#   Hasegawa N, Matsubara S, Shiraishi A, Satake H,
#   and Kajihara H.
#   Phylogenomic inference of zooid miniaturization
#   during colonial evolution in stolidobranch ascidians.

set -euo pipefail
shopt -s nullglob

# User-defined settings
THREADS=20
OUTPUT_DIR="mafft_out"

# Check software availability
if ! command -v mafft >/dev/null 2>&1; then
    echo "Error: MAFFT was not found in PATH." >&2
    exit 1
fi

# Identify input files
files=(processed_*.fa processed_*.faa)

if (( ${#files[@]} == 0 )); then
    echo "Error: No processed FASTA files found." >&2
    exit 1
fi

# Prevent mixing results from different runs
if [[ -d "$OUTPUT_DIR" ]] && [[ -n "$(ls -A "$OUTPUT_DIR")" ]]; then
    echo "Error: Output directory is not empty." >&2
    exit 1
fi

mkdir -p "$OUTPUT_DIR"

echo "Input orthogroups: ${#files[@]}"
echo "Alignment method: E-INS-i"
echo "Threads: $THREADS"

# Align each orthogroup
for file in "${files[@]}"; do

    outputName="${file%.*}_mafft.fa"

    echo "Aligning: $file"

    mafft \
        --amino \
        --thread "$THREADS" \
        --genafpair \
        --maxiterate 1000 \
        --inputorder \
        "$file" > "$OUTPUT_DIR/$outputName"

done

echo "Alignment completed."
echo "Output directory: $OUTPUT_DIR"
