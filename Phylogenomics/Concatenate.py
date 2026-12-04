#!/usr/bin/env python3

"""
Concatenate orthogroup alignments into a supermatrix.

Missing taxa are represented by gaps of the corresponding
alignment length.

Usage:
    python3 /path/to/Concatenate.py

To reproduce the original orthogroup order:
    python3 /path/to/Concatenate.py \
        --reference /path/to/GeneIndexData.txt

Output:
    Concatenate.fa
    GeneIndexData.txt

Reference:
    Hasegawa N., Matsubara S., Shiraishi A., Satake H.,
    and Kajihara H.
    Phylogenomic inference of zooid miniaturization during
    colonial evolution in stolidobranch ascidians.
"""

import argparse
import re
from pathlib import Path


# ==================================================
# Read FASTA alignments
# ==================================================

def read_fasta(filepath):

    records = {}
    taxon = None
    sequence = []

    with filepath.open() as handle:

        for line in handle:

            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):

                if taxon is not None:
                    records[taxon] = "".join(sequence)

                taxon = line[1:].strip()

                if not taxon:
                    raise ValueError(
                        f"Empty taxon ID in {filepath}"
                    )

                if taxon in records:
                    raise ValueError(
                        f"Duplicate taxon {taxon} in {filepath}"
                    )

                sequence = []

            else:

                if taxon is None:
                    raise ValueError(
                        f"Invalid FASTA format in {filepath}"
                    )

                sequence.append(line)

        if taxon is not None:
            records[taxon] = "".join(sequence)

    if not records:
        raise ValueError(f"No sequences in {filepath}")

    lengths = {len(seq) for seq in records.values()}

    if len(lengths) != 1 or 0 in lengths:
        raise ValueError(
            f"Invalid alignment lengths in {filepath}"
        )

    return records


# ==================================================
# Identify orthogroup files
# ==================================================

def find_orthogroups():

    files = sorted(
        Path(".").glob("processed_*_mafft_trim.fa")
    )

    if not files:
        raise FileNotFoundError(
            "No trimmed orthogroup alignments found."
        )

    orthogroups = {}

    for filepath in files:

        match = re.fullmatch(
            r"processed_(OG\d+)_mafft_trim\.fa",
            filepath.name
        )

        if match is None:
            raise ValueError(
                f"Invalid orthogroup filename: {filepath}"
            )

        orthogroup = match.group(1)

        if orthogroup in orthogroups:
            raise ValueError(
                f"Duplicate orthogroup: {orthogroup}"
            )

        orthogroups[orthogroup] = filepath

    return orthogroups


# ==================================================
# Read reference orthogroup coordinates
# ==================================================

def read_reference(filepath):

    coordinates = []
    seen = set()
    expected_start = 1

    with filepath.open() as handle:

        for line in handle:

            line = line.strip()

            if not line:
                continue

            match = re.fullmatch(
                r"(OG\d+)\s*=\s*(\d+)\s*-\s*(\d+)",
                line
            )

            if match is None:
                raise ValueError(
                    f"Invalid reference entry: {line}"
                )

            orthogroup = match.group(1)
            start = int(match.group(2))
            end = int(match.group(3))

            if orthogroup in seen:
                raise ValueError(
                    f"Duplicate reference ID: {orthogroup}"
                )

            if start != expected_start or end < start:
                raise ValueError(
                    f"Invalid coordinates: {line}"
                )

            seen.add(orthogroup)
            coordinates.append((orthogroup, start, end))

            expected_start = end + 1

    return coordinates


# ==================================================
# Main
# ==================================================

def main():

    parser = argparse.ArgumentParser(
        description="Concatenate orthogroup alignments."
    )

    parser.add_argument(
        "--reference",
        type=Path,
        default=None,
        help="Reference GeneIndexData.txt defining "
             "orthogroup order and coordinates."
    )

    args = parser.parse_args()

    alignment_output = Path("Concatenate.fa")
    index_output = Path("GeneIndexData.txt")

    # Prevent accidental overwriting
    for filepath in [alignment_output, index_output]:

        if filepath.exists():
            raise FileExistsError(
                f"Output file already exists: {filepath}"
            )

    orthogroups = find_orthogroups()

    # Determine orthogroup order
    reference = None

    if args.reference is not None:

        reference = read_reference(args.reference)

        order = [
            orthogroup
            for orthogroup, start, end in reference
        ]

        missing = set(order) - set(orthogroups)
        extra = set(orthogroups) - set(order)

        if missing or extra:
            raise ValueError(
                f"Missing orthogroups: {sorted(missing)}\n"
                f"Extra orthogroups: {sorted(extra)}"
            )

    else:

        order = sorted(orthogroups)

    print("========== Settings ==========")
    print("Input orthogroups:", len(order))

    if reference is not None:
        print("Orthogroup order: reference")
    else:
        print("Orthogroup order: sorted identifiers")

    # Read alignments and collect all taxa
    alignments = {}
    taxa = {}

    for orthogroup in order:

        records = read_fasta(
            orthogroups[orthogroup]
        )

        alignments[orthogroup] = records

        for taxon in records:
            taxa.setdefault(taxon, None)

    # Initialize concatenated sequences
    concatenated = {
        taxon: []
        for taxon in taxa
    }

    coordinates = []
    start = 1

    # Concatenate alignments
    for orthogroup in order:

        records = alignments[orthogroup]

        length = len(next(iter(records.values())))
        end = start + length - 1

        coordinates.append(
            (orthogroup, start, end)
        )

        for taxon in taxa:

            sequence = records.get(
                taxon,
                "-" * length
            )

            concatenated[taxon].append(sequence)

        start = end + 1

    total_length = start - 1

    # Verify the reference coordinates
    if reference is not None:

        if coordinates != reference:
            raise ValueError(
                "Generated coordinates do not match "
                "the reference GeneIndexData.txt."
            )

        print("Reference coordinates: exact match")

    # Construct and validate concatenated sequences
    sequences = {
        taxon: "".join(parts)
        for taxon, parts in concatenated.items()
    }

    if any(
        len(sequence) != total_length
        for sequence in sequences.values()
    ):
        raise ValueError(
            "Inconsistent concatenated sequence lengths."
        )

    # Write the concatenated alignment
    with alignment_output.open("w") as handle:

        for taxon, sequence in sequences.items():

            handle.write(f">{taxon}\n")
            handle.write(f"{sequence}\n")

    # Write one-based inclusive coordinates
    with index_output.open("w") as handle:

        for orthogroup, start, end in coordinates:

            handle.write(
                f"{orthogroup} = {start}-{end}\n"
            )

    print("\n========== Summary ==========")
    print("Orthogroups:", len(order))
    print("Taxa:", len(taxa))
    print("Alignment length:", total_length)
    print("Alignment:", alignment_output)
    print("Coordinates:", index_output)
    print("Concatenation completed successfully.")


if __name__ == "__main__":
    main()

