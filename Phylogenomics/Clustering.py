#!/usr/bin/env python3

"""
Orthogroup filtering and representative sequence selection.

This script selects the longest amino acid sequence for each
taxon within each orthogroup and filters orthogroups according
to predefined taxon coverage criteria.

To reproduce the original phylogenomic dataset,
Phallusia mammillata is excluded from the taxon count
used for orthogroup filtering, but its sequences are
retained in the output FASTA files.

Usage:
    Place orthogroup FASTA files, list1.txt, and list2.txt
    in the working directory.

    python3 /path/to/Clustering.py

Input:
    *.fa or *.faa
    list1.txt
    list2.txt

Output:
    out/processed_*.fa

Reference:
    Hasegawa N., Matsubara S., Shiraishi A., Satake H.,
    and Kajihara H.
    Phylogenomic inference of zooid miniaturization during
    colonial evolution in stolidobranch ascidians.
"""

from pathlib import Path
import re


# ==================================================
# User-defined settings
# ==================================================

MIN_TAXA_LIST1 = 31
MIN_TAXA_LIST2 = 8

OUTPUT_DIR = Path("out")

# Taxa excluded from coverage calculations.
# Their sequences are retained in the output.
EXCLUDED_FROM_COUNT_LIST1 = set()

EXCLUDED_FROM_COUNT_LIST2 = {
    "Phallusia_mammillata"
}


# ==================================================
# Read taxon lists
# ==================================================

def read_taxon_list(filepath):
    """Read taxon identifiers from a text file."""

    with filepath.open() as handle:
        return {
            line.strip()
            for line in handle
            if line.strip()
        }


# ==================================================
# Extract taxon identifiers
# ==================================================

def get_taxon_name(sequence_id):
    """Remove the numerical suffix from a sequence ID."""

    sequence_id = sequence_id.strip()

    return re.sub(r"\d+$", "", sequence_id)


# ==================================================
# Read FASTA records
# ==================================================

def read_fasta(filepath):
    """Read FASTA records, including multiline sequences."""

    sequence_id = None
    sequence = []

    with filepath.open() as handle:

        for line in handle:

            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):

                if sequence_id is not None:
                    yield sequence_id, "".join(sequence)

                sequence_id = line[1:].strip()
                sequence = []

            else:
                sequence.append(line)

        if sequence_id is not None:
            yield sequence_id, "".join(sequence)


# ==================================================
# Select representative sequences
# ==================================================

def select_longest_sequences(filepath):
    """Select the longest sequence for each taxon."""

    representatives = {}

    for sequence_id, sequence in read_fasta(filepath):

        taxon = get_taxon_name(sequence_id)

        if (
            taxon not in representatives
            or len(sequence) > len(representatives[taxon])
        ):
            representatives[taxon] = sequence

    return representatives


# ==================================================
# Write processed FASTA files
# ==================================================

def write_fasta(filepath, sequences):
    """Write all representative sequences in FASTA format."""

    with filepath.open("w") as handle:

        for taxon, sequence in sequences.items():

            handle.write(f">{taxon}\n")
            handle.write(f"{sequence}\n")


# ==================================================
# Main
# ==================================================

def main():

    list1 = read_taxon_list(Path("list1.txt"))
    list2 = read_taxon_list(Path("list2.txt"))

    if list1 & list2:
        raise ValueError("The two taxon lists overlap.")

    # Validate taxa excluded from coverage calculations
    if not EXCLUDED_FROM_COUNT_LIST1 <= list1:
        raise ValueError(
            "Excluded taxa are not present in list1."
        )

    if not EXCLUDED_FROM_COUNT_LIST2 <= list2:
        raise ValueError(
            "Excluded taxa are not present in list2."
        )

    # Define taxa used for orthogroup filtering
    count_list1 = list1 - EXCLUDED_FROM_COUNT_LIST1
    count_list2 = list2 - EXCLUDED_FROM_COUNT_LIST2

    if not 1 <= MIN_TAXA_LIST1 <= len(count_list1):
        raise ValueError("Invalid minimum coverage for list1.")

    if not 1 <= MIN_TAXA_LIST2 <= len(count_list2):
        raise ValueError("Invalid minimum coverage for list2.")

    # Identify input orthogroup files
    input_files = sorted(
        filepath
        for filepath in Path(".").iterdir()
        if filepath.is_file()
        and filepath.suffix.lower() in {".fa", ".faa"}
    )

    if not input_files:
        raise FileNotFoundError("No input FASTA files found.")

    # Prevent mixing results from different runs
    if OUTPUT_DIR.exists() and any(OUTPUT_DIR.iterdir()):
        raise FileExistsError(
            "The output directory is not empty. "
            "Move or rename it before running this script."
        )

    OUTPUT_DIR.mkdir(exist_ok=True)

    print("========== Settings ==========")
    print(f"Taxa in list1: {len(list1)}")
    print(f"Taxa in list2: {len(list2)}")

    print(f"Countable taxa in list1: {len(count_list1)}")
    print(f"Countable taxa in list2: {len(count_list2)}")

    print(
        "Excluded from count (list1):",
        sorted(EXCLUDED_FROM_COUNT_LIST1)
    )

    print(
        "Excluded from count (list2):",
        sorted(EXCLUDED_FROM_COUNT_LIST2)
    )

    print(f"Minimum taxa from list1: {MIN_TAXA_LIST1}")
    print(f"Minimum taxa from list2: {MIN_TAXA_LIST2}")
    print(f"Input orthogroups: {len(input_files)}")
    print()

    retained = 0
    excluded = 0

    for filepath in input_files:

        sequences = select_longest_sequences(filepath)
        taxa = set(sequences)

        # Count only taxa eligible for coverage calculations
        count1 = len(taxa & count_list1)
        count2 = len(taxa & count_list2)

        if (
            count1 < MIN_TAXA_LIST1
            or count2 < MIN_TAXA_LIST2
        ):
            excluded += 1
            continue

        output_path = OUTPUT_DIR / f"processed_{filepath.name}"

        # Retain all representative sequences, including taxa
        # excluded from coverage calculations.
        write_fasta(output_path, sequences)

        retained += 1

    print("========== Summary ==========")
    print(f"Input orthogroups: {len(input_files)}")
    print(f"Retained orthogroups: {retained}")
    print(f"Excluded orthogroups: {excluded}")
    print(f"Output directory: {OUTPUT_DIR}")
    print("Original input files were not modified.")


if __name__ == "__main__":
    main()

