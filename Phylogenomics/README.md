# Phylogenomic analysis

## 1. Data files

| File | Description |
| --- | --- |
| `alignment.fa` | Concatenated amino acid alignment used for phylogenomic inference. |
| `partition.nex` | Partition information used for phylogenomic inference. |
| `MLtree.newic` | Maximum likelihood tree in Newick format. |
| `BItree.newic` | Bayesian inference tree in Newick format. |
| `GeneIndexData.txt` | Orthogroup identifiers and their one-based inclusive coordinates in the concatenated alignment. |
| `list1.txt` | List of 33 OTUs represented by transcriptomic data. |
| `list2.txt` | List of nine OTUs represented by data obtained from ANISEED. |

## 2. Scripts

Run each script from a separate working directory containing the required input files. The original orthogroup FASTA files are not included in this repository. All Python scripts require Python 3 and use only the standard library.

| Script | Function | Required input files in the working directory | Output | Requirements |
| --- | --- | --- | --- | --- |
| `remove_line_breaks.py` | Converts multiline FASTA sequences to single-line sequences (optional). | `*.fa`, `*.faa`, or `*.fasta` | `output/*_no_linebreaks.fa` | Python 3 |
| `Clustering.py` | Selects the longest sequence per OTU and filters orthogroups. | Orthogroup FASTA files (`*.fa` or `*.faa`), `list1.txt`, `list2.txt` | `out/processed_*` (original FASTA extension retained) | Python 3 |
| `RunMafft.sh` | Aligns amino acid sequences using E-INS-i. | `processed_*.fa` or `processed_*.faa` | `mafft_out/*_mafft.fa` | Bash; MAFFT 7.520 |
| `RuntrimAL.sh` | Trims alignments using `-strictplus`. | `processed_*_mafft.fa` | `trimal_out/*_mafft_trim.fa` | Bash; trimAl 1.4 rev15 |
| `Concatenate.py` | Concatenates trimmed alignments and generates orthogroup coordinates. | `processed_*_mafft_trim.fa` | `Concatenate.fa`, `GeneIndexData.txt` | Python 3 |

For `Clustering.py`, FASTA sequence identifiers must match the OTU identifiers in the taxon lists, optionally followed by numerical suffixes.

For `Concatenate.py`, specify the distributed `GeneIndexData.txt` using the `--reference` option to use the original orthogroup order and verify the coordinates. Without this option, orthogroups are concatenated in sorted identifier order. Keep the reference file outside the working directory to avoid a conflict with the output file of the same name.

## 3. Citation

If you use the scripts or datasets provided in this directory, please cite the following study:

Hasegawa N., Matsubara S., Shiraishi A., Satake H., and Kajihara H. (2026) Phylogenomic inference of zooid miniaturization during colonial evolution in stolidobranch ascidians. *iScience* XX(X): XXXXXX. https://doi.org/XXXXXXXXXX

Please also cite the original publications describing the software used in your analysis.
