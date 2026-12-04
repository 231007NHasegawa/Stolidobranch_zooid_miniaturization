# Phylogenomic inference of zooid miniaturization during colonial evolution in stolidobranch ascidians

## Overview

Colonial animals, such as ascidians, bryozoans, and corals, consist of modules known as zooids. While colonial animals generally possess smaller modules than individuals of their solitary relatives, the evolutionary processes underlying this size difference remain poorly understood.

In this study, we investigated the evolution of coloniality and body/zooid size in stolidobranch ascidians using a transcriptome-based phylogeny of 1,883 genes from 42 species. Our ancestral-state reconstructions suggested multiple independent acquisitions of coloniality. Within a colonial styelid clade, zooid length decreased overall, although the extent of reduction differed between its two major lineages.

We also developed a simple quantitative model linking zooid size to colony-area expansion, providing a working hypothesis for interpreting the evolutionary patterns of zooid miniaturization.

This repository provides the datasets and analytical scripts supporting the phylogenomic and comparative analyses reported in:

Hasegawa N., Matsubara S., Shiraishi A., Satake H., and Kajihara H. (2026) Phylogenomic inference of zooid miniaturization during colonial evolution in stolidobranch ascidians. *iScience* XX(X): XXXXXX. https://doi.org/XXXXXXXXXX

---

## Repository Contents

The repository is organized into five directories according to the analytical procedures described in the associated study. Each directory contains the relevant datasets, analytical scripts, and a README file describing their contents, usage, and software requirements.

| Directory | Description |
| --- | --- |
| [Phylogenomics](./Phylogenomics/) | Phylogenomic datasets, inferred phylogenetic trees, and scripts for orthogroup filtering, sequence alignment, trimming, and concatenation. |
| [Binary_trait_ASR](./Binary_trait_ASR/) | Bayesian ancestral-state reconstruction of five binary traits, including prior sensitivity analysis and MCMC convergence diagnostics. |
| [Joint_and_marginal_ASR](./Joint_and_marginal_ASR/) | Maximum-likelihood joint and marginal ancestral-state reconstruction and estimation of joint state probabilities. |
| [Syncarpa_sensitivity](./Syncarpa_sensitivity/) | Sensitivity analysis of ancestral-state reconstruction to alternative coloniality coding of *Syncarpa composita*. |
| [Body_zooid_length](./Body_zooid_length/) | Comparative analyses of body/zooid length, including PGLS, ancestral length reconstruction, branch-specific length changes, and evolutionary model sensitivity analyses. |

---

## Analytical Methods

### Phylogenomic Analysis

Orthologous gene sequences were identified using OrthoFinder. Selected orthogroups were aligned using MAFFT, trimmed using trimAl, and concatenated into a supermatrix comprising 1,883 orthogroups from 42 species.

Phylogenetic trees were inferred using maximum-likelihood and Bayesian methods with IQ-TREE and ExaBayes, respectively.

The concatenated alignment, partition scheme, inferred trees, and associated scripts are provided in [Phylogenomics](./Phylogenomics/).

### Bayesian Ancestral-State Reconstruction of Binary Traits

The evolutionary histories of five binary traits associated with coloniality were reconstructed using BayesTraits.

Prior sensitivity analyses and MCMC convergence diagnostics were performed to evaluate the robustness of ancestral-state estimates.

The input datasets and analytical pipeline are provided in [Binary_trait_ASR](./Binary_trait_ASR/).

### Joint and Marginal Ancestral-State Reconstruction

Maximum-likelihood joint and marginal ancestral-state reconstructions were performed using phytools. Joint state probabilities along successive ancestral nodes were also calculated to examine evolutionary transitions in coloniality-related traits.

The input datasets and analytical scripts are provided in [Joint_and_marginal_ASR](./Joint_and_marginal_ASR/).

### Sensitivity Analysis of Coloniality Coding

The influence of alternative coloniality coding of *Syncarpa composita* on ancestral-state estimates was evaluated using maximum-likelihood analyses in BayesTraits.

The input datasets and analytical script are provided in [Syncarpa_sensitivity](./Syncarpa_sensitivity/).

### Evolutionary Analysis of Body/Zooid Length

The relationship between coloniality and body/zooid length was examined using phylogenetic generalized least squares (PGLS).

Ancestral body/zooid lengths and branch-specific relative length changes were estimated using Bayesian ancestral-state reconstruction. MCMC convergence diagnostics and comparisons among alternative evolutionary models were performed to evaluate the robustness and model dependence of the estimates.

The input datasets and analytical pipeline integrating the nine analytical steps described in the associated study are provided in [Body_zooid_length](./Body_zooid_length/).

---

## References for Software

The following references and resources describe the principal software and packages used in the phylogenomic and comparative analyses.

### Phylogenomic analyses

- **OrthoFinder** — Emms & Kelly (2015) *Genome Biology* 16: 157. https://doi.org/10.1186/s13059-015-0721-2
- **MAFFT** — Katoh & Standley (2013) *Molecular Biology and Evolution* 30: 772–780. https://doi.org/10.1093/molbev/mst010
- **trimAl** — Capella-Gutiérrez et al. (2009) *Bioinformatics* 25: 1972–1973. https://doi.org/10.1093/bioinformatics/btp348
- **ModelFinder** — Kalyaanamoorthy et al. (2017) *Nature Methods* 14: 587–589. https://doi.org/10.1038/nmeth.4285
- **IQ-TREE 2** — Minh et al. (2020) *Molecular Biology and Evolution* 37: 1530–1534. https://doi.org/10.1093/molbev/msaa015
- **UFBoot2** — Hoang et al. (2018) *Molecular Biology and Evolution* 35: 518–522. https://doi.org/10.1093/molbev/msx281
- **PartitionFinder 2** — Lanfear et al. (2016) *Molecular Biology and Evolution* 34: 772–773. https://doi.org/10.1093/molbev/msw260
- **Relaxed clustering algorithm (rcluster)** — Lanfear et al. (2014) *BMC Evolutionary Biology* 14: 82. https://doi.org/10.1186/1471-2148-14-82
- **RAxML** — Stamatakis (2006) *Bioinformatics* 22: 2688–2690. https://doi.org/10.1093/bioinformatics/btl446
- **ExaBayes** — Aberer et al. (2014) *Molecular Biology and Evolution* 31: 2553–2556. https://doi.org/10.1093/molbev/msu236

### Comparative phylogenetic analyses

- **BayesTraits** — Pagel & Meade. https://www.evolution.reading.ac.uk/BayesTraits.html
- **phytools** — Revell (2024) *PeerJ* 12: e16505. https://doi.org/10.7717/peerj.16505
- **phylolm** — Ho & Ané (2014) *Systematic Biology* 63: 397–408. https://doi.org/10.1093/sysbio/syu005
- **mvMORPH** — Clavel et al. (2015) *Methods in Ecology and Evolution* 6: 1311–1319. https://doi.org/10.1111/2041-210X.12420
- **ArviZ** — Kumar et al. (2019) *Journal of Open Source Software* 4: 1143. https://doi.org/10.21105/joss.01143

### Phylogenetic tree processing

- **ape** — Paradis & Schliep (2019) *Bioinformatics* 35: 526–528. https://doi.org/10.1093/bioinformatics/bty633
- **Biopython** — Cock et al. (2009) *Bioinformatics* 25: 1422–1423. https://doi.org/10.1093/bioinformatics/btp163

---

## Citation

If you use the scripts or datasets provided in this repository, please cite the following study:

Hasegawa N., Matsubara S., Shiraishi A., Satake H., and Kajihara H. (2026) Phylogenomic inference of zooid miniaturization during colonial evolution in stolidobranch ascidians. *iScience* XX(X): XXXXXX. https://doi.org/XXXXXXXXXX

Please also cite the original publications describing the software used in your analysis.

---

## Data Availability

The datasets and analytical scripts supporting the phylogenomic and comparative analyses are available in this repository:

https://github.com/231007NHasegawa/Stolidobranch_zooid_miniaturization

Raw RNA-seq reads generated in this study are available in the NCBI Sequence Read Archive (SRA) under BioProject accession number PRJNA880804.

https://www.ncbi.nlm.nih.gov/bioproject/PRJNA880804

Additional supporting data are provided in the supplemental information accompanying the associated article.

---

## License

The original datasets and documentation provided in this repository are licensed under the [Creative Commons Attribution 4.0 International License (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/). See [LICENSE-DATA](./LICENSE-DATA).

The original analytical scripts are released under the [MIT License](https://opensource.org/license/mit). See [LICENSE-CODE](./LICENSE-CODE).

Third-party data and software remain subject to their respective licenses.

If you use the datasets or scripts in your research, please cite the associated article as indicated in the Citation section.
