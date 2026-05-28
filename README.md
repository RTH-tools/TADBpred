# TADBpred: Assessing the Heterogeneity of Topologically Associating Domain Boundaries

TADBpred is a software package for assessing the heterogeneity of topologically associating domain (TAD) boundaries and predicting whether genomic regions contain TAD boundaries.

This repository contains computational pipelines, processed TAD boundary datasets, and machine learning models related to TAD boundary prediction in large human genomic contexts.

---

## Installation

### Prerequisites

The software has been tested with the following versions:

| Software / Package | Version |
|---|---:|
| bedtools | 2.31.1 |
| jellyfish | 2.2.6 |
| python | 3.8.20 |
| bioframe | 0.7.2 |
| fuzzy-c-means | 1.6.3 |
| hdbscan | 0.8.27 |
| matplotlib | 3.7.5 |
| numpy | 1.23.5 |
| pandas | 2.0.3 |
| scikit-learn | 0.24.0 |
| scipy | 1.10.1 |
| seaborn | 0.13.2 |
| shap | 0.44.1 |
| statsmodels | 0.14.1 |
| xgboost | 2.0.1 |
| pybigwig | 0.3.22 |

### Install with Conda

The environment can be installed using Conda:

```bash
conda env create -f tad.yml
```

After installation, activate the environment:

```bash
conda activate tad
```

---

## Contents of TADBpred

The repository contains three main folders:

```text
TADBpred/
├── analysis/
├── prediction/
└── processed_TAD_boundary/
```

---

### `analysis/`

This folder contains the computational pipeline used to merge TAD boundaries from multiple TAD samples.

This folder is relevant to the manuscript:

> **Systematical evaluation of the heterogeneity of topologically associating domain boundaries in large genomic context in human**

---

### `prediction/`

This folder contains the machine learning model used to predict whether genomic regions contain TAD boundaries.

This folder is relevant to the manuscript:

> **Integrating heterogeneity into topologically associating domain boundary prediction in large genomic context in human**

---

### `processed_TAD_boundary/`

This folder contains processed datasets generated using the `analysis` pipeline.

It includes two datasets:

1. A dataset merged from the **DomainCaller** dataset
2. A dataset merged from the **InsulationScore** dataset

The **DomainCaller** dataset was used as the training set for the TADBpred model, while the **InsulationScore** dataset was used as an independent test set.

This folder is relevant to both manuscripts listed above.

---

## Additional Information

Detailed information can be found in the individual `README.md` files inside each folder.

---

## Citations

If you use the processed TAD boundary dataset or the pipeline for merging TAD boundaries, please cite:

> **Systematical evaluation of the heterogeneity of topologically associating domain boundaries in large genomic context in human**  
> Ying Sun, Niels Tommerup, Lars Juhl Jensen, Jan Gorodkin*.  
> *Submitted.*

If you use the tool to predict TAD boundaries, please cite:

> **Integrating heterogeneity into topologically associating domain boundary prediction in large genomic context in human**  
> Ying Sun, Lars Juhl Jensen, Niels Tommerup, Jan Gorodkin*.  
> *Submitted.*

---

## Licensing

TADBpred is released under the Business Source License (BSL). It grants you
the right to copy, modify, create derivative works, redistribute, and make
non-production use of it. For production uses please
consult the Additional Use clause in the version of the BSL license provided
with the software or contact software+tad@rth.dk for advice. Each dated version of
the license turns into the more permissive Apache License v2.0 after four
years.

Please read the complete license before usage.


## Contact

For problems, questions, or bug reports, please contact:

<software+tad@rth.dk>
