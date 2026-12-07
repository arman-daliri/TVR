<div align="center">

# Triangle Volume Rate (TVR)

**An explainable, phylogeny-guided metric for measuring the quality of imputation methods on meta-proteomics data for gastric cancer detection**

<p>
  <img src="https://img.shields.io/badge/Python-3776AB?style=for-the-badge&logo=python&logoColor=white" alt="Python">
  <img src="https://img.shields.io/badge/Jupyter-F37626?style=for-the-badge&logo=jupyter&logoColor=white" alt="Jupyter">
  <img src="https://img.shields.io/badge/Polars-CD792C?style=for-the-badge&logo=polars&logoColor=white" alt="Polars">
  <img src="https://img.shields.io/badge/pandas-150458?style=for-the-badge&logo=pandas&logoColor=white" alt="pandas">
  <img src="https://img.shields.io/badge/NumPy-013243?style=for-the-badge&logo=numpy&logoColor=white" alt="NumPy">
  <img src="https://img.shields.io/badge/scikit--learn-F7931E?style=for-the-badge&logo=scikitlearn&logoColor=white" alt="scikit-learn">
  <img src="https://img.shields.io/badge/AnnData-2E7D32?style=for-the-badge" alt="AnnData">
</p>

</div>

---

## Overview

Mass-spectrometry proteomics data typically contain a large fraction of missing values, and many imputation methods exist to fill them. Choosing among them is hard because the true values are unknown.

**Triangle Volume Rate (TVR)** addresses this by asking a biological question: *does the imputed data still agree with the phylogenetic tree of the organisms its proteins come from?*

1. Proteins are mapped to their source organisms (UniProtKB / UniParc → `taxId` → full taxonomic lineage).
2. Protein intensities are aggregated into an **organism × sample** abundance matrix.
3. The imputed matrix is scored with three clustering-quality indices, each under three distance measures, against the taxonomy-derived grouping.
4. The three scores form the edges of a **triangular pyramid**; its volume is the TVR. A smaller pyramid indicates a more phylogeny-consistent, and therefore better, imputation.

The pyramid construction places no restriction on the number of metrics: additional metrics can be added as additional faces.

## Method

### Scoring matrix

Each imputed dataset receives a 3 × 3 score matrix:

|                       | Aitchison | Hellinger | Angular (cosine) |
|-----------------------|:---------:|:---------:|:----------------:|
| **Calinski–Harabasz (CH)** | ✓ | ✓ | ✓ |
| **Davies–Bouldin (DB)**    | ✓ | ✓ | ✓ |
| **Silhouette (S)**         | ✓ | ✓ | ✓ |

Euclidean distance is replaced by the three alternatives above because it is poorly suited to compositional data with complex topology.

### Orientation

So that a smaller value always means better quality, the scores are transformed:

```
CH ← 1 / CH
S  ← 1 / (1 + S)
DB  is used as is (closer to 0 is better)
```

### Pyramid volume

The three transformed scores lie on three mutually perpendicular axes that meet at point **C**: `DB` on the x-axis, `CH` on the z-axis and `S` on the y-axis (the pyramid height *h*). The triangle (C, DB, CH) is the base, with angle θ between its two sides.

```
B_s = 1/2 · DB · CH · sin(θ)        (base area)
TVR = 1/3 · B_s · S                 (pyramid volume)
```

θ is an adjustable parameter that scales the pyramid and may be chosen to suit the application.

## Data

The study uses the publicly available tongue-coating proteomics dataset of gastric cancer patients (DIA mass spectrometry).

| Item | Value |
|------|-------|
| Source | OMIX accession **OMIX002843** (BioProject **PRJCA014464**) |
| Samples | 360 (180 gastric cancer, 180 healthy controls) |
| Split | 240 training / 120 test |
| Proteins quantified (raw) | 15,586 |
| After removing all-zero features | 6,636 |
| Common to train and test after cleaning | **6,146** |
| Missing values after cleaning | 45–60 % |

**Acquisition pipeline:** raw files → `MSConvert` (`.mzML`) → `FragPipe` with `DIA-NN` quantification. The spectral library was obtained from the authors of the original study.

## Repository structure

```
TVR/
├── Assets/                         # Figures
├── H5AD/                           # Organism × sample AnnData files
├── ML Models/                      # Downstream machine-learning models
├── Preprocessed/                   # Cleaned protein matrices
├── Cleaner.py                      # Protein-level data cleaning
├── H5AD.ipynb                      # Protein → taxId → lineage → AnnData
├── ClusterQualityEvaluator.ipynb   # 3 × 3 scoring matrix and TVR
└── README.md
```

## Pipeline

### 1. Cleaning — `Cleaner.py`

The `Clean` class reads the FragPipe output (Excel) and applies seven sequential filters:

| Step | Operation |
|:----:|-----------|
| 1 | Drop rows with empty or null protein names |
| 2 | Drop proteins whose values are all zero or null |
| 3 | Drop contaminants (identifiers containing `contam`) |
| 4 | Drop entries with `RepID=unknown` |
| 5 | Rename identifiers starting with `k77` to their RepID |
| 6 | Remove unclassified human gut-metagenome RepIDs (blacklist) |
| 7 | Collapse duplicate proteins by summing intensities |

```python
from Cleaner import Clean

cleaner = Clean("test_all_patients_fragpipe_results_raw.xlsx")
cleaned = cleaner.run_filters(output_path="CleanedTest.csv")
```

The same procedure is applied to the training and test sets, and the intersection of their features is kept.

### 2. Phylogenetic mapping — `H5AD.ipynb`

Five steps convert the protein table into an organism-level matrix:

1. Query UniProt for each RepID; keep active UniProtKB entries, and look up deactivated ones in UniParc.
2. Expand UniParc entries to their cross-references (EMBL / GenBank / RefSeq) and candidate `taxId`s.
3. Select the best `taxId` per protein (active UniProtKB first, then RefSeq / GenBank / EMBL).
4. Retrieve the full lineage and normalise it to a fixed schema: root → domain → kingdom → phylum → order → family → genus → species → strain.
5. Replace the protein index with the selected `taxId` and sum intensities per organism.

The result is stored as an **AnnData** (`.h5ad`) object: `adata.X` holds the organism × sample abundances, `adata.obs` the lineage annotations and `adata.var` the sample metadata.

### 3. Evaluation — `ClusterQualityEvaluator.ipynb`

Computes the 3 × 3 matrix of CH, DB and Silhouette scores under Aitchison, Hellinger and angular distance for each imputed dataset, then derives the TVR.

## Installation

```bash
git clone https://github.com/arman-daliri/TVR.git
cd TVR
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install polars fastexcel numpy pandas scipy scikit-learn anndata jupyter
```

> Package list is indicative; consult the imports at the top of each script and notebook for the exact requirements.

## Computing TVR from three scores

A minimal, self-contained illustration of the formulas above:

```python
import math

def tvr(ch: float, db: float, s: float, theta_deg: float) -> float:
    """Triangle Volume Rate from raw CH, DB and Silhouette scores."""
    ch_t = 1.0 / ch              # CH <- 1 / CH
    s_t = 1.0 / (1.0 + s)        # S  <- 1 / (1 + S)
    base = 0.5 * db * ch_t * math.sin(math.radians(theta_deg))
    return base * s_t / 3.0      # TVR = (1/3) * B_s * S
```

Lower values indicate a smaller pyramid and a more phylogeny-consistent imputation.

## Citation

If you use TVR in your work, please cite:

```bibtex
@article{daliri_tvr,
  title   = {Triangle Volume Rate (TVR): An explainable metric for measuring the imputation methods quality on meta proteomics data for gastric cancer detection},
  author  = {Daliri, Arman and others},
  journal = {TO BE COMPLETED},
  year    = {TO BE COMPLETED}
}
```

## Acknowledgements

The proteomics dataset originates from the tongue-coating gastric cancer study deposited at OMIX (OMIX002843) by Zhejiang Cancer Hospital.

## License

Add a license file (for example MIT) and state it here.

## Contact

For questions or issues, please open an issue in this repository.
