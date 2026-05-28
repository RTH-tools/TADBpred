# TADBpred: TAD Boundary Prediction

TADBpred is a machine learning-based method designed to predict whether a given genomic region is a TAD boundary.

---

## Installation

### Prerequisites

The software has been tested with the following versions:

| Software / Package | Version |
|---|---:|
| numpy | 1.24.4 |
| pandas | 1.5.3 |
| xgboost | 2.0.1 |
| scikit-learn | 1.1.2 |
| bedtools | 2.31.1 |

---

## Download Required Files

Before running TADBpred, download the required files using:

```bash
bash ./dataset/download.sh
```

---

## Input File

The input file should be a BED file with four columns:

| Column | Description |
|---|---|
| `chrom` | Chromosome name |
| `start` | Start coordinate of the genomic region |
| `end` | End coordinate of the genomic region |
| `label` | User-defined label for the genomic region |

---

## Run TADBpred

Before running the script, modify the paths in `TADBpred.sh`, including:

- The path to the trained model
- The input file path
- The output folder path

Then run TADBpred using the following command:

```bash
bash ./TADBpred.sh
```

---

## Output File

The output file contains the prediction results for each genomic region.

| Column | Description |
|---|---|
| `chrom` | Chromosome name of the genomic region |
| `start` | Start coordinate of the genomic region |
| `end` | End coordinate of the genomic region |
| `label` | User-defined label for the genomic region |
| `GC` | GC content of the genomic region |
| `boundary` | Prediction result indicating whether the region is a TAD boundary |
| `Prob_boundary` | Predicted probability that the region is a TAD boundary |

---

## Explanation of Output Columns

### `GC`

The `GC` column shows the GC content of each genomic region.

- If `GC >= 0.42`, the region is predicted using the **GC-rich model**.
- If `GC < 0.42`, the region is predicted using the **AT-rich model**.

### `boundary`

The `boundary` column shows whether the genomic region is predicted as a TAD boundary.

| Value | Meaning |
|---:|---|
| `1` | The region is predicted as a TAD boundary |
| `0` | The region is predicted as a non-boundary region |

### `Prob_boundary`

The `Prob_boundary` column shows the predicted probability that the genomic region is a TAD boundary.

- If `Prob_boundary > 0.5`, the region is predicted as a TAD boundary.
- If `Prob_boundary <= 0.5`, the region is predicted as a non-boundary region.
