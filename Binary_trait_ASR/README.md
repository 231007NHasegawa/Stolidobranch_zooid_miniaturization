# Binary ancestral-state reconstruction

## 1. Data files

| File | Description |
| --- | --- |
| `inputs/tree.nexus` | Rooted phylogenetic tree in NEXUS format. |
| `inputs/coloniality/trait_data.txt` | Binary character data for coloniality. |
| `inputs/common_cloacal/trait_data.txt` | Binary character data for the common cloacal cavity. |
| `inputs/peribranchial/trait_data.txt` | Binary character data for peribranchial budding. |
| `inputs/vascular/trait_data.txt` | Binary character data for vascular budding. |
| `inputs/vasal/trait_data.txt` | Binary character data for vasal budding. |

Each character data file contains OTU identifiers and their corresponding character states. OTU identifiers must match those in the input phylogenetic tree.

## 2. Scripts

### binary_trait.py

**Function**

This script performs binary ancestral-state reconstruction using BayesTraits and summarizes the analytical results.

The analytical procedure consists of five steps:

1. Maximum likelihood estimation.
2. Bayesian ancestral-state reconstruction using multiple uniform prior distributions.
3. MCMC convergence diagnostics.
4. Evaluation of sensitivity to prior distributions and selection of prior bounds.
5. Calculation of expected ancestral-state probabilities (EAPs).

**Input**

- A rooted, bifurcating phylogenetic tree in NEXUS format.
- Binary character data files organized as shown in Section 1.

**Output**

- Maximum likelihood estimates.
- MCMC output files.
- MCMC convergence diagnostics.
- Comparisons among prior distributions.
- Selected prior bounds.
- Expected ancestral-state probabilities.
- Posterior summaries of transition rates.

**Requirements**

- Python 3.10.22 (tested version).
- Python packages listed in `requirements.txt`.
- BayesTraits V4.0.1.

The BayesTraits executable must be obtained separately.

### requirements.txt

This file specifies the Python packages required to run `binary_trait.py`.

## 3. Analytical settings

| Parameter | Setting |
| --- | --- |
| Independent ML runs | 5 |
| MLTries | 200 |
| Independent MCMC runs per prior | 5 |
| MCMC iterations | 10,000,000 |
| Burn-in | 2,500,000 |
| Sampling frequency | 1,000 |
| Uniform prior lower bound | 0 |
| Candidate upper bounds | 5, 10, 20, 40, 60, 80, 100 |
| R-hat | < 1.01 |
| Bulk ESS | >= 500 |
| Tail ESS | >= 500 |
| Maximum absolute difference in EAPs | <= 0.05 |
| Mean absolute difference in EAPs | <= 0.02 |

The candidate prior bounds are screened using the maximum transition rate estimated by maximum likelihood.

The smallest converged prior bound that satisfies the stability criteria against all larger converged bounds is selected, provided that at least one larger converged bound is available.

The final EAPs are calculated by averaging posterior probabilities across the five independent MCMC runs.

Further details are provided in the Materials and Methods of the associated study.

## 4. Citation

If you use the scripts or datasets provided in this directory, please cite the following study:

Hasegawa N., Matsubara S., Shiraishi A., Satake H., and Kajihara H. (2026) Phylogenomic inference of zooid miniaturization during colonial evolution in stolidobranch ascidians. *iScience* XX(X): XXXXXX. https://doi.org/XXXXXXXXXX

Please also cite the original publications describing the software used in your analysis.
