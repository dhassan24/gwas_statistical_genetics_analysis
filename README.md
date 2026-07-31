# GWAS Statistical Genetics Analysis

A Python-based statistical genetics project integrating genome-wide association study (GWAS) analysis, LD Score Regression, genetic correlation, Bayesian colocalization, and genomic visualization.

This repository demonstrates an end-to-end workflow for investigating genetic architecture and shared genetic signals using GWAS summary statistics. The project includes custom lightweight Python implementations of key statistical genetics methods alongside an exploratory analysis notebook and selected visual outputs.

---

## Project Overview

Genome-wide association studies identify genetic variants associated with complex traits and diseases. However, significant associations alone do not fully explain:

- How much phenotypic variation is attributable to common genetic variation
- Whether two traits share a common genetic architecture
- Whether association signals at a genomic locus are consistent with a shared causal variant
- How genetic effects vary across genomic regions

This project addresses these questions through a combination of:

1. GWAS summary-statistics analysis
2. SNP-based heritability estimation
3. Genetic correlation analysis
4. Bayesian colocalization
5. Genomic visualization and spatial interpolation

---

## Repository Structure

```text
gwas-statistical-genetics-analysis/
│
├── analysis/
│   └── gwas_statistical_genetics_analysis.ipynb
│
├── scripts/
│   ├── ldsc_lite.py
│   └── coloc_lite.py
│
├── figures/
│   ├── bcat2_kriging.png
│   └── pcsk9_kriging.png
│
├── .gitignore
└── README.md
```

### `analysis/`

Contains the primary Jupyter Notebook for data exploration, statistical analysis, visualization, and interpretation.

### `scripts/`

Contains lightweight Python implementations of statistical genetics methods:

- `ldsc_lite.py`
  - SNP-based heritability estimation
  - Genetic correlation estimation
  - Iteratively reweighted least-squares regression
  - Delete-a-block jackknife standard errors

- `coloc_lite.py`
  - Approximate Bayes factor calculation
  - Bayesian colocalization analysis
  - Posterior probabilities for hypotheses H0–H4
  - Per-SNP posterior probabilities under the shared-causal-variant hypothesis

### `figures/`

Contains selected genomic visualizations generated during the analysis.

---

## Methods

### 1. GWAS Summary-Statistics Analysis

GWAS summary statistics were explored and processed to characterize genetic association signals across the genome.

Key analytical steps include:

- Data inspection and quality assessment
- Variant-level filtering
- Association-signal visualization
- Evaluation of genomic patterns

### 2. LD Score Regression

LD Score Regression (LDSC) was used to estimate:

- **SNP-based heritability (`h²`)**: the proportion of phenotypic variance attributable to the additive effects of measured common genetic variants
- **Genetic correlation (`r_g`)**: the degree to which two traits share genetic influences

The implementation uses weighted regression with iterative weight updates and delete-a-block jackknife estimation for uncertainty quantification.

### 3. Bayesian Colocalization

Bayesian colocalization was used to evaluate whether two association signals at a genomic locus are consistent with a shared causal variant.

The analysis evaluates five hypotheses:

| Hypothesis | Interpretation |
|---|---|
| **H0** | Neither trait is associated with the locus |
| **H1** | Only trait 1 is associated |
| **H2** | Only trait 2 is associated |
| **H3** | Both traits are associated, but with distinct causal variants |
| **H4** | Both traits are associated and share a causal variant |

The `coloc_lite.py` implementation also calculates per-SNP posterior probabilities under the H4 hypothesis.

### 4. Genomic Visualization

Selected genomic regions were visualized to examine the spatial distribution and local structure of association signals.

Example outputs include:

#### PCSK9 region

![PCSK9 genomic visualization](figures/pcsk9_kriging.png)

#### BCAT2 region

![BCAT2 genomic visualization](figures/bcat2_kriging.png)

---

## Installation

Clone the repository:

```bash
git clone https://github.com/YOUR-USERNAME/gwas-statistical-genetics-analysis.git
cd gwas-statistical-genetics-analysis
```

Create and activate a Python environment:

```bash
python -m venv .venv
```

### Windows Git Bash

```bash
source .venv/Scripts/activate
```

### macOS/Linux

```bash
source .venv/bin/activate
```

Install the required packages:

```bash
pip install numpy pandas scipy matplotlib seaborn jupyter
```

---

## Running the Analysis

Launch Jupyter from the repository root:

```bash
jupyter notebook
```

Then open:

```text
analysis/gwas_statistical_genetics_analysis.ipynb
```

The notebook may require access to the original GWAS summary statistics and LD-score reference data. These large or externally sourced datasets are not included in this repository.

---

## Dependencies

The primary Python dependencies include:

- Python
- NumPy
- pandas
- SciPy
- Matplotlib
- Seaborn
- Jupyter

Additional dependencies may be required depending on the notebook environment and input datasets.

---

## Data Availability

Large GWAS summary-statistics files and reference datasets are not included in this repository.

Users interested in reproducing the analysis should obtain the appropriate GWAS summary statistics and LD-score reference data from their original public or authorized sources.

---

## Notes

The lightweight implementations in `scripts/` were developed for educational, exploratory, and portfolio purposes. They are intended to demonstrate the underlying statistical methodology and computational workflow rather than serve as production replacements for extensively validated statistical genetics software.

---

## Author

**Danya Hassan**

M.S. Human Genetics and Genomic Data Analytics  
Computational Biology | Bioinformatics | Statistical Genetics

---

## License

This project is currently shared for educational and portfolio purposes.
