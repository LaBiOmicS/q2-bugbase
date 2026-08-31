# q2-bugbase: QIIME 2 Plugin for BugBase Microbial Phenotype Prediction

[![PyPI version](https://img.shields.io/pypi/v/q2-bugbase.svg)](https://pypi.org/project/q2-bugbase/)
[![Bioconda](https://img.shields.io/badge/bioconda-q2--bugbase-blue.svg)](https://bioconda.github.io/recipes/q2-bugbase/README.html)
[![QIIME 2 Library](https://img.shields.io/badge/QIIME%202%20Library-bugbase-purple.svg)](https://library.qiime2.org)
[![Build Status](https://github.com/LaBiOmics/q2-bugbase/actions/workflows/ci.yml/badge.svg)](https://github.com/LaBiOmics/q2-bugbase/actions)
[![License: BSD-3-Clause](https://img.shields.io/badge/License-BSD--3--Clause-blue.svg)](https://opensource.org/licenses/BSD-3-Clause)

> **Predict High-Level Microbial Phenotypes (Gram Staining, Oxygen Tolerance, Biofilm, Pathogenicity, Stress Tolerance) Directly in QIIME 2**  
> Developed and maintained by **LaBiOmics / UMC (Bioinformatics & Microbiome Unit)**.  
> Official Repository: [https://github.com/LaBiOmics/q2-bugbase](https://github.com/LaBiOmics/q2-bugbase)

---

## 📚 Table of Contents

- [Overview](#-overview)
- [Key Features](#-key-features)
- [Predicted Phenotypes](#-predicted-phenotypes)
- [Installation](#-installation)
- [Quick Start & Usage Tutorial](#-quick-start--usage-tutorial)
  - [1. Environment Diagnostic Check](#1-environment-diagnostic-check)
  - [2. Predicting Phenotypes (QIIME 2 CLI)](#2-predicting-phenotypes-qiime-2-cli)
  - [3. Generating Summary Visualizations (.qzv)](#3-generating-summary-visualizations-qzv)
  - [4. Python API Usage](#4-python-api-usage)
- [Parameter Reference](#-parameter-reference)
- [Best Practices & Methodological Recommendations](#-best-practices--methodological-recommendations)
- [Output Specification](#-output-specification)
- [Testing & Quality Assurance](#-testing--quality-assurance)
- [Citation](#-citation)
- [License & Support](#-license--support)

---

## 🔬 Overview

`q2-bugbase` is an official QIIME 2 plugin that implements the **BugBase** framework ([Ward et al. 2017](https://doi.org/10.1101/133926)) natively within QIIME 2. It enables researchers to map amplicon sequence variants (ASVs) or operational taxonomic units (OTUs) from `FeatureTable[Frequency]` and `FeatureData[Taxonomy]` artifacts to 9 high-level physiological and biological phenotypes.

By integrating reference genome probabilities from the IMG/NCBI databases and implementing 16S rRNA gene copy-number normalization, `q2-bugbase` bridges modern QIIME 2 workflows with functional trait prediction without requiring legacy QIIME 1 installations or external R dependencies.

---

## ✨ Key Features

- **Native QIIME 2 Artifact Support:** Works seamlessly with `FeatureTable[Frequency]` and `FeatureData[Taxonomy]` input artifacts.
- **16S rRNA Copy-Number Normalization:** Automatically adjusts raw read counts based on estimated 16S rRNA operon copies across bacterial clades.
- **Multi-Database Taxonomy Fallback:** Supports SILVA, Greengenes / Greengenes2, GTDB, HOMD, and custom taxonomy strings using hierarchical rank matching (Genus $\rightarrow$ Family $\rightarrow$ Order $\rightarrow$ Class $\rightarrow$ Phylum).
- **Interactive Visualizer (.qzv):** Generates self-contained Bootstrap 5 HTML dashboards for exploratory analysis and report generation.
- **Downstream Compatibility:** Produces standard `FeatureTable[Frequency]` artifacts containing phenotype abundances, compatible with all downstream QIIME 2 diversity, ordination, and statistical plugins (`q2-diversity`, `q2-sample-classifier`, etc.).

---

## 🧬 Predicted Phenotypes

`q2-bugbase` maps microbiome taxonomy profiles to 9 high-level microbial physiological traits:

| Phenotype Key | Trait Category | Description / Biological Relevance |
| :--- | :--- | :--- |
| **`Gram_Negative`** | Cell Wall Structure | Abundance of Gram-negative bacterial populations |
| **`Gram_Positive`** | Cell Wall Structure | Abundance of Gram-positive bacterial populations |
| **`Aerobic`** | Oxygen Metabolism | Obligate aerobic microbial abundance |
| **`Anaerobic`** | Oxygen Metabolism | Obligate anaerobic microbial abundance |
| **`Facultatively_Anaerobic`** | Oxygen Metabolism | Facultative anaerobic microbial abundance |
| **`Contains_Mobile_Elements`** | Genetic Adaptation | Bacteria harboring mobile genetic elements (plasmids/transposons) |
| **`Forms_Biofilms`** | Ecological Behavior | Biofilm-forming capacity |
| **`Potentially_Pathogenic`** | Host Interaction | Human pathogenicity potential based on reference pathogen databases |
| **`Stress_Tolerant`** | Physiological Defense | Oxidative stress tolerance capability |

---

## 💻 Installation

### Option 1: Via Conda / Mamba (Recommended)

Ensure your QIIME 2 environment is active before installing:

```bash
conda activate qiime2-amplicon-2024.10  # or your active QIIME 2 environment
conda install -c bioconda -c conda-forge q2-bugbase
```

### Option 2: Via PyPI

```bash
pip install q2-bugbase
```

### Option 3: From Source (Development Version)

```bash
git clone https://github.com/LaBiOmics/q2-bugbase.git
cd q2-bugbase
pip install -e .
```

---

## 🚀 Quick Start & Usage Tutorial

### 1. Environment Diagnostic Check

Verify your installation and database integrity using the command-line helper:

```bash
q2-bugbase-check
```

### 2. Predicting Phenotypes (QIIME 2 CLI)

Predict microbial phenotypes from feature tables and taxonomy classifications:

```bash
qiime bugbase predict-phenotypes \
  --i-table table.qza \
  --i-taxonomy taxonomy.qza \
  --p-normalize \
  --p-copy-number-normalize \
  --o-phenotype-table phenotype_table.qza
```

### 3. Generating Summary Visualizations (.qzv)

Generate an interactive summary dashboard (.qzv) to view phenotype proportions across samples:

```bash
qiime bugbase summarize-phenotypes \
  --i-table phenotype_table.qza \
  --m-metadata-file sample-metadata.tsv \
  --o-visualization phenotype_summary.qzv
```

You can view the resulting `.qzv` file using [QIIME 2 View](https://view.qiime2.org) or locally via:

```bash
qiime tools view phenotype_summary.qzv
```

### 4. Python API Usage

`q2-bugbase` can also be called directly within Python scripts or Jupyter Notebooks:

```python
import qiime2
from qiime2.plugins.bugbase.actions import predict_phenotypes, summarize_phenotypes

# Load QIIME 2 artifacts
table = qiime2.Artifact.load("table.qza")
taxonomy = qiime2.Artifact.load("taxonomy.qza")

# Predict phenotypes
pheno_results = predict_phenotypes(
    table=table,
    taxonomy=taxonomy,
    normalize=True,
    copy_number_normalize=True,
    min_abundance=0.0
)

# Access output FeatureTable artifact
phenotype_table_artifact = pheno_results.phenotype_table
phenotype_table_artifact.save("phenotype_table.qza")

# Generate visualization
summary_results = summarize_phenotypes(
    table=phenotype_table_artifact
)
summary_results.visualization.save("phenotype_summary.qzv")
```

---

## ⚙️ Parameter Reference

### Action `bugbase predict-phenotypes`

| Parameter | Type | Default | Description |
| :--- | :--- | :--- | :--- |
| `--i-table` | `FeatureTable[Frequency]` | Required | Input ASV/OTU feature abundance table. |
| `--i-taxonomy` | `FeatureData[Taxonomy]` | Required | Feature taxonomy classifications matching feature IDs in `--i-table`. |
| `--p-normalize` | `Bool` | `True` | Rescales predicted phenotype abundances to relative percentages (0–100%) per sample. |
| `--p-copy-number-normalize` | `Bool` | `True` | Corrects feature counts by estimated 16S rRNA gene copy numbers before mapping phenotypes. |
| `--p-min-abundance` | `Float` | `0.0` | Minimum total phenotype abundance threshold required to retain a phenotype column. |
| `--o-phenotype-table` | `FeatureTable[Frequency]` | Required | Output phenotype feature table artifact. |

### Action `bugbase summarize-phenotypes`

| Parameter | Type | Default | Description |
| :--- | :--- | :--- | :--- |
| `--i-table` | `FeatureTable[Frequency]` | Required | Phenotype abundance table generated by `predict-phenotypes`. |
| `--m-metadata-file` | `Metadata` | Optional | Sample metadata file for sample group breakdown. |
| `--o-visualization` | `Visualization` | Required | Output QIIME 2 visualization bundle (`.qzv`). |

---

## 📋 Best Practices & Methodological Recommendations

1. **Use Multi-Database Consensus Taxonomy:**  
   High-quality, consensus taxonomy classification (e.g., using `q2-consensus-taxonomy`) improves taxonomy mapping resolution across BugBase reference genomes.
2. **Always Keep 16S Copy-Number Normalization Enabled:**  
   Bacterial genomes vary significantly in 16S rRNA operon counts (from 1 copy in *Mycoplasma* to $\ge 10$ copies in *Bacillus*). Enabling `--p-copy-number-normalize` prevents overestimation of high-copy clades.
3. **Exploratory Screening Tool:**  
   BugBase predictions represent inferred genomic traits based on reference database annotations (IMG/NCBI). They provide valuable screening hypotheses but should be validated with targeted metagenomics, metabolomics, or physiological assays when drawing mechanistic conclusions.

---

## 📊 Output Specification

The output `phenotype_table.qza` is a standard `FeatureTable[Frequency]` where:
- **Sample IDs** match the original input sample IDs.
- **Observation IDs (Features)** represent the 9 predicted phenotype categories.
- **Values** represent relative percentage abundances (when `--p-normalize` is enabled) or raw phenotype-weighted abundances.

---

## 🧪 Testing & Quality Assurance

To execute unit tests across the plugin codebase:

```bash
pytest
```

---

## 📜 Citation

If you use `q2-bugbase` in your research, please cite:

1. **BugBase Algorithm:**  
   Ward T, Larson J, Vila J, Deych B, Chung Z, Patel P, et al. (2017) BugBase: Predict microbiome phenotypes from 16S rRNA gene sequences. *bioRxiv*: 133926. https://doi.org/10.1101/133926

2. **QIIME 2 Framework:**  
   Bolyen E, Rideout JR, Dillon MR, Bokulich NA, et al. (2019) Reproducible, interactive, scalable and extensible microbiome data science using QIIME 2. *Nature Biotechnology* 37: 852–857. https://doi.org/10.1038/s41587-019-0209-9

---

## ⚖️ License & Support

- **License:** BSD 3-Clause License. See [LICENSE](LICENSE) for details.
- **Issue Tracker:** [https://github.com/LaBiOmics/q2-bugbase/issues](https://github.com/LaBiOmics/q2-bugbase/issues)
- **Developed by:** LaBiOmics / UMC (Bioinformatics & Microbiome Unit)
