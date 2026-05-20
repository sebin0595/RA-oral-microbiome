# The Oral Microbiome in Rheumatoid Arthritis

This repository contains the data and analysis code accompanying our study of the
**salivary (oral) microbiome in rheumatoid arthritis (RA)**. Using shotgun
metagenomic profiling, we characterize multi-kingdom microbial communities
(bacteria, fungi, and viruses) together with their functional potential, and we
ask two questions:

1. **How does the oral microbiome differ between RA patients and non-RA controls?**
2. **Does the baseline oral microbiome distinguish treatment responders (R) from non-responders (NR)?**

The repository is organized so that every published figure can be reproduced from
the processed data tables and the analysis notebooks.

---

## Study overview

- **Sample type:** saliva swabs
- **Cohort:** 77 participants — 43 RA and 34 non-RA controls
- **RA treatment response:** within the RA group, patients are classified as
  responders (`Y`) or non-responders (`N`) based on the change in disease
  activity (Δ DAS-28-ESR / `Good_Rx`)
- **Microbial kingdoms profiled:** bacteria, fungi, viruses
- **Functional profiling:** MetaCyc pathways and reactions (HUMAnN-style output)

---

## Repository structure

```
.
├── 00_Data_Preprocessing/      # Notebooks: raw → clean metadata, sample filtering
├── 01_Processed_Data/          # Cleaned metadata + filtered/relative-abundance matrices
├── 02_Figure_Notebooks/        # Analysis notebooks & R scripts (one set per figure)
├── 03_Output_Figures/          # Final figure panels (PDF)
├── 04_Output_Cytoscape/        # Node/edge tables for correlation networks
└── 99_Original_Data/           # Raw normalized count tables, taxonomy, MaAsLin2 output
```

### `00_Data_Preprocessing/`
| File | Purpose |
|------|---------|
| `00_raw_to_clean_metadata.ipynb` | Clean and harmonize the clinical metadata |
| `01_filter_out_samples_from_matrices.ipynb` | Restrict count matrices to QC-passing samples |

### `01_Processed_Data/`
Cleaned metadata (`cleaned_metadata.tsv`, and the RA-only subset
`cleaned_metadata_RA.tsv`) plus, for each kingdom and for the MetaCyc pathways,
the filtered count matrices and their relative-abundance (`_rel_abundance`)
versions.

### `02_Figure_Notebooks/`
| File | Figure | Analysis |
|------|--------|----------|
| `Figure_1_OAvsRA_Overview.ipynb` | Fig. 1 | RA vs non-RA community overview |
| `Figure_1_PERMANOVA_analysis.R` | Fig. 1 | Beta-diversity / PERMANOVA |
| `Figure_2_RvsNR_Overview.ipynb` | Fig. 2 | Responder vs non-responder overview |
| `Figure_2DE.R`, `Figure_2EF.R` | Fig. 2 | Diversity statistics |
| `Figure_3_DA_analysis.ipynb` | Fig. 3 | Differential abundance (MaAsLin2) |
| `Figure_4_functional_pathway_analysis.ipynb` | Fig. 4 | Functional pathway analysis + correlation network |
| `Figure_4_PERMANOVA_analysis.R` | Fig. 4 | Functional PERMANOVA |
| `Figure_5_Machine_learning_analysis.ipynb` | Fig. 5 | XGBoost classification + SHAP |
| `EXTRA.ipynb` | Suppl. | Supplementary figures |

### `99_Original_Data/`
Source tables produced upstream of this repository: normalized count matrices per
kingdom (`*_final_normalized_count.tsv`), bacterial taxonomy, host–virus profiles
(`HROV_HOST_PROFILE_vOTU_LEVEL.tsv`), pathway/reaction matrices, and the
per-feature MaAsLin2 differential-abundance results.

---

## Methods at a glance

- **Diversity** — alpha diversity (Chao1, Shannon, Simpson) and beta diversity
  with PERMANOVA on Bray–Curtis distances (`vegan`).
- **Differential abundance** — MaAsLin2 (outputs provided in `99_Original_Data/`).
- **Functional analysis** — MetaCyc pathway/reaction abundance with
  feature–feature correlation networks visualized in Cytoscape
  (`04_Output_Cytoscape/`).
- **Machine learning** — XGBoost classifiers with SHAP-based feature attribution
  for RA-vs-control and responder-vs-non-responder prediction.

---

## Software environment

**Python** (figure notebooks):
`pandas`, `numpy`, `scipy`, `statsmodels`, `scikit-learn`, `xgboost`, `shap`,
`scikit-bio`, `matplotlib`, `seaborn`, `adjustText`

**R** (diversity / PERMANOVA scripts):
`vegan`, `dplyr`, `tidyr`, `ggplot2`

**External tools:** MaAsLin2 (differential abundance), Cytoscape (network
visualization).

A minimal Python setup:

```bash
pip install pandas numpy scipy statsmodels scikit-learn xgboost shap scikit-bio matplotlib seaborn adjustText
```

---

## Reproducing the figures

1. (Optional) Re-run preprocessing in `00_Data_Preprocessing/` to regenerate the
   tables in `01_Processed_Data/` from `99_Original_Data/`.
2. Open the relevant notebook in `02_Figure_Notebooks/` and run all cells; PDFs
   are written to `03_Output_Figures/`.
3. Run the R scripts (`Rscript Figure_1_PERMANOVA_analysis.R`) for the
   diversity/PERMANOVA panels. Scripts assume they are run from the repository
   root (paths are relative, e.g. `./99_Original_Data/...`).

---

## Data availability

Processed count matrices, metadata, and analysis outputs needed to reproduce all
figures are included in this repository. Raw sequencing reads are available
through the data repository / accession noted in the publication.

---

## Citation

If you use this code or data, please cite the associated publication.
*(Citation details will be added upon publication.)*

---

## Contact

For questions about the analysis or data, please open an issue or contact the
corresponding author listed in the publication.
