# Body/zooid length evolution

## 1. Data files

- `tree.nexus`: Rooted phylogenetic tree containing 42 OTUs.
- `Styelidae_length.txt`: Body/zooid lengths in millimetres for
  42 OTUs, including one OTU with missing data (`-`).
- `body_length.csv`: Taxonomic information, coloniality,
  body/zooid lengths, natural-log-transformed lengths,
  and sources of length data.
- `pgls_groups.tsv`: Definitions of taxon exclusion scenarios
  for PGLS and groups for descriptive statistics.

## 2. Scripts

### ancestral_length_pipeline.py

Python pipeline integrating the nine analytical steps described
in the Methods of the associated article.

| Step | Analysis |
| --- | --- |
| 1 | PGLS and descriptive statistics, including lineage exclusion analyses |
| 2 | Bayesian estimation of evolutionary model parameters using BayesTraits |
| 3 | Five independent MCMC runs for ancestral length reconstruction |
| 4 | Expected a posteriori (EAP) estimates, credible intervals, and MCMC diagnostics |
| 5 | Comparison of ancestral lengths with the mean length of extant Clade A taxa |
| 6 | Branch-specific relative length changes, MCMC diagnostics, and export of figure and supplementary data |
| 7 | Maximum-likelihood model sensitivity analysis using BM1, BMS, and OU1 |
| 8 | Descriptive comparison of Bayesian estimates with BM1 estimates |
| 9 | Comparison of ancestral lengths and branch-specific changes among models |

Raw length measurements are transformed using natural logarithms
before analysis. Posterior samples are individually back-transformed
to millimetres before calculating EAP estimates.

### pgls_analysis.R

Performs PGLS under Brownian motion and Pagel's lambda models,
together with descriptive statistics (Step 1).

### model_sensitivity.R

Fits BM1, BMS, and OU1 models and estimates ancestral lengths
and branch-specific changes (Step 7). Both root treatments
of OU1 are evaluated. The stem branch of Clade A is assigned
to the outside regime in the BMS model.

### check_bm_mcmc_vs_bm1.R

Compares Bayesian ancestral length estimates with BM1 estimates
and decomposes their differences into run-weighting,
back-transformation (Jensen gap), and log-centre components
(Step 8).

The three R scripts are called automatically by the Python pipeline.

### Execution

Run the following command from the `Body_zooid_length` directory
to execute all nine steps:

    python3 ancestral_length_pipeline.py --bt /path/to/BayesTraitsV4

When using Windows R from WSL, specify the Rscript executable:

    python3 ancestral_length_pipeline.py \
        --bt /path/to/BayesTraitsV4 \
        --rscript "/mnt/c/Program Files/R/R-4.6.2/bin/Rscript.exe"

Replace the example executable paths with the actual installation paths.

Individual steps can be selected using `--step`, `--steps`,
`--from-step`, and `--to-step`, provided that the required
outputs from preceding steps are available.

The default output directory is `length_pipeline_output_methods/`,
with separate subdirectories for each analytical step.

### MCMC settings

- Model: Continuous Random Walk (Model A).
- Tree scaling: `ScaleTrees 0.1`.
- Iterations: 100,000,000.
- Burn-in: 25,000,000.
- Step 3 sampling interval: 1,000.
- Step 3 independent runs: 5.
- Step 3 random seeds: 12345, 67890, 24680, 13579, 97531.
- MCMC diagnostic criteria: rank-normalized R-hat < 1.01,
  bulk ESS >= 500, and tail ESS >= 500.

Model parameters estimated in Step 2 are saved using `SaveModels`
and loaded in each Step 3 run using `LoadModels`.

## 3. Software requirements

- BayesTraits 4.0.1
- Python 3.10.22
- Biopython 1.88
- NumPy 2.2.6
- ArviZ 0.23.4
- SciPy 1.15.2
- pandas 2.3.3
- R 4.6.2
- ape 5.8-1
- phylolm 2.6.5
- phytools 2.5-2
- mvMORPH 1.2.3

Python package versions are specified in `requirements.txt`.
BayesTraits and R must be installed separately.

## 4. Citation

If you use the scripts or datasets provided in this directory, please cite the following study:

Hasegawa N., Matsubara S., Shiraishi A., Satake H., and Kajihara H. (2026) Phylogenomic inference of zooid miniaturization during colonial evolution in stolidobranch ascidians. *iScience* XX(X): XXXXXX. https://doi.org/XXXXXXXXXX

Please also cite the original publications describing the software used in your analysis.
