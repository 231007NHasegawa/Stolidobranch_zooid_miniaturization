#!/usr/bin/env python3

"""
Convert multiline FASTA sequences into single-line sequences.

FASTA headers and sequence contents are preserved.
Original input files are not modified.

Usage:
    Run this script in the directory containing FASTA files.

    python3 /path/to/remove_line_breaks.py

Input:
    *.fa, *.faa, or *.fasta

Output:
    output/*_no_linebreaks.fa

Reference:
    Hasegawa N., Matsubara S., Shiraishi A., Satake H.,
    and Kajihara H.
    Phylogenomic inference of zooid miniaturization during
    colonial evolution in stolidobranch ascidians.
"""

from pathlib import Path


# ==================================================
# User-defined settings
# ==================================================

OUTPUT_DIR = Path("output")

FASTA_EXTENSIONS = {".fa", ".faa", ".fasta"}


# ==================================================
# Read FASTA records
# ==================================================

def read_fasta(filepath):
    """Read FASTA records containing multiline sequences."""

    header = None
    sequence = []

    with filepath.open() as handle:

        for line in handle:

            line = line.rstrip("\r\n")

            if not line.strip():
                continue

            if line.startswith(">"):

                if header is not None:
                    yield header, "".join(sequence)

                header = line
                sequence = []

            else:

                if header is None:
                    raise ValueError(
                        f"Invalid FASTA format: {filepath}"
                    )

                sequence.append(line.strip())

        if header is not None:
            yield header, "".join(sequence)


# ==================================================
# Convert FASTA files
# ==================================================

def main():

    input_files = sorted(
        filepath
        for filepath in Path(".").iterdir()
        if filepath.is_file()
        and filepath.suffix.lower() in FASTA_EXTENSIONS
    )

    if not input_files:
        raise FileNotFoundError("No FASTA files found.")

    OUTPUT_DIR.mkdir(exist_ok=True)

    output_names = [
        f"{filepath.stem}_no_linebreaks.fa"
        for filepath in input_files
    ]

    if len(output_names) != len(set(output_names)):
        raise ValueError("Duplicate output filenames.")

    total_sequences = 0

    print("========== Settings ==========")
    print("Input FASTA files:", len(input_files))
    print("Output directory:", OUTPUT_DIR)
    print()

    for filepath, output_name in zip(
        input_files, output_names
    ):

        output_path = OUTPUT_DIR / output_name

        records = list(read_fasta(filepath))

        if not records:
            raise ValueError(
                f"No FASTA records found: {filepath}"
            )

        if any(not sequence for header, sequence in records):
            raise ValueError(
                f"Empty FASTA sequence: {filepath}"
            )

        with output_path.open("w") as handle:

            for header, sequence in records:

                handle.write(f"{header}\n")
                handle.write(f"{sequence}\n")

        total_sequences += len(records)

        print(
            f"Processed: {filepath.name} "
            f"({len(records)} sequences)"
        )

    print("\n========== Summary ==========")
    print("Processed files:", len(input_files))
    print("Processed sequences:", total_sequences)
    print("Output directory:", OUTPUT_DIR)
    print("Original input files were not modified.")


if __name__ == "__main__":
    main()

