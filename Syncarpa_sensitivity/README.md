# Sensitivity analysis of coloniality coding in Syncarpa composita

## 1. Data files

| File | Description |
| --- | --- |
| `inputs/tree.nexus` | Rooted, bifurcating phylogenetic tree in NEXUS format. |
| `inputs/coloniality/trait_data.txt` | Binary character data for coloniality, with Syncarpa composita coded as colonial. |

Both files are identical to the corresponding files provided in `Binary_trait_ASR/`.

## 2. Scripts

### syncarpa_ml_sensitivity.py

**Function**

Evaluates the sensitivity of maximum likelihood ancestral-state reconstruction to the coloniality coding of Syncarpa composita.

The script automatically generates three coding scenarios:

- Colonial (C).
- Unknown (-).
- Solitary (S).

All other character states remain unchanged.

Five independent ML runs are performed for each scenario, with 200 optimization attempts per run (MLTries 200). The run with the highest log likelihood is selected for each scenario.

Ancestral-state probabilities and favored ancestral states are compared across all internal nodes.

**Input**

- `inputs/tree.nexus`
- `inputs/coloniality/trait_data.txt`
- `../Binary_trait_ASR/binary_trait.py`

**Execution**

Run the following command from the `Syncarpa_sensitivity/` directory:

```bash
python3 syncarpa_ml_sensitivity.py --exe /path/to/BayesTraitsV4 --stage all
```

**Output**

Results are written to `results_syncarpa_ml_sensitivity/`.

| File | Description |
| --- | --- |
| `input_manifest.json` | Input information and analytical settings. |
| `input_variants.tsv` | Coding scenarios and random seeds. |
| `node_commands.txt` | BayesTraits commands for internal-node reconstruction. |
| `node_lookup.tsv` | Correspondence between internal node identifiers and descendant OTUs. |
| `ml_run_audit.tsv` | Log likelihoods and transition rates from individual ML runs. |
| `ml_parameter_summary.tsv` | Selected ML estimates and variation among runs. |
| `all_node_probabilities_long.tsv` | Ancestral-state probabilities under each coding scenario. |
| `all_node_comparison.tsv` | Comparison of ancestral-state probabilities and favored states across all internal nodes. |
| `focal_node_comparison.tsv` | Comparison of ancestral-state probabilities at focal nodes. |
| `overall_change_summary.tsv` | Summary of changes in ancestral-state probabilities and favored states. |

## 3. Software requirements

- Python 3.10 or later.
- Biopython 1.88.
- BayesTraits V4.0.1.

This script uses the node-tagging and ML output parsing functions provided in `../Binary_trait_ASR/binary_trait.py`. The repository directory structure must therefore be preserved.

The BayesTraits executable must be obtained separately.

## 4. Citation

If you use the scripts or datasets provided in this directory, please cite the following study:

Hasegawa N., Matsubara S., Shiraishi A., Satake H., and Kajihara H. (2026) Phylogenomic inference of zooid miniaturization during colonial evolution in stolidobranch ascidians. *iScience* XX(X): XXXXXX. https://doi.org/XXXXXXXXXX

Please also cite the original publications describing the software used in your analysis.
