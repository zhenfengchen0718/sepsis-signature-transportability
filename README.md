# Transportability of sepsis transcriptomic signatures

Code and analysis for the study:

> **Outcome-derived transcriptomic signatures do not transport across sepsis cohorts, whereas subtype-derived scores retain prognostic value: a three-cohort comparative study**

This repository reproduces every table and figure in the manuscript from three public whole-blood expression datasets. No primary data are included; all datasets are downloaded from GEO.

---

## What the analysis does

1. Derives four molecular subtypes in GSE65682 by consensus clustering (discovery subset, n = 263).
2. Builds an 11-gene score for the subtype with the worst prognosis (C3) by lasso + Firth penalized logistic regression.
3. Tests that score in two independent cohorts (GSE95233, GSE57065) in four ways:
   - locked-model external validation,
   - logistic recalibration,
   - leave-one-dataset-out re-selection against mortality,
   - expansion of the panel from 11 to 60 genes.

**Headline result:** the internal AUC of 0.990 falls to 0.690 (95% CI 0.543–0.838) externally; outcome-derived signatures transfer at chance level (AUC 0.53–0.64); the score nevertheless identifies a severe subgroup in both external cohorts (AUC 0.776 and 0.873).

---

## Repository layout

```
├── scripts/
│   ├── R/            analysis pipeline (R 4.6.2)
│   └── python/       figure composition (Python 3.11)
├── data/             place downloaded GEO files here (not tracked)
├── results/          analysis outputs (not tracked)
├── docs/             brief analysis notes
├── submission/       manuscript, figures, tables, supplementary
├── environment.yml   Python environment
├── install_R_packages.R
└── run_all.R         runs the pipeline end to end
```

---

## Data

All three datasets are public and require no access application.

| Cohort | GEO accession | Platform | Role |
|---|---|---|---|
| GSE65682 (MARS) | GSE65682 | GPL13667 (HG-U219) | discovery + internal validation |
| GSE95233 | GSE95233 | GPL570 (HG-U133 Plus 2.0) | external validation 1 |
| GSE57065 | GSE57065 | GPL570 (HG-U133 Plus 2.0) | external validation 2 |

Download the **series matrix** files and place them in `data/` with these exact names:

```
data/GSE65682_series_matrix.txt.gz
data/GSE95233_series_matrix.txt.gz
data/GSE57065_series_matrix.txt.gz
```

```bash
# FTP-over-HTTPS (works when ftp.ncbi.nlm.nih.gov is throttled)
BASE=https://ftp-trace.ncbi.nlm.nih.gov/geo/series
curl -L -o data/GSE65682_series_matrix.txt.gz $BASE/GSE65nnn/GSE65682/matrix/GSE65682_series_matrix.txt.gz
curl -L -o data/GSE95233_series_matrix.txt.gz $BASE/GSE95nnn/GSE95233/matrix/GSE95233_series_matrix.txt.gz
curl -L -o data/GSE57065_series_matrix.txt.gz $BASE/GSE57nnn/GSE57065/matrix/GSE57065_series_matrix.txt.gz
```

> **Note on downloads.** From mainland China, `ftp.ncbi.nlm.nih.gov` is frequently rate-limited to
> 5–20 KB/s and returns HTTP 503 under parallel connections. `ftp-trace.ncbi.nlm.nih.gov` performs
> substantially better; the 107 MB GSE65682 matrix can be fetched with 6 concurrent range requests in
> about 20 minutes. Always verify the byte count (107,130,282 for GSE65682) and test gzip integrity
> before parsing.

---

## Requirements

**R 4.6.2** with Bioconductor 3.24. Install with:

```bash
Rscript install_R_packages.R
```

Key packages: `GEOquery`, `limma`, `ConsensusClusterPlus`, `IOBR`, `GSVA`, `clusterProfiler`,
`glmnet`, `logistf`, `pROC`, `survival`, `survminer`, `ComplexHeatmap`, `pheatmap`,
`hgu219.db`, `hgu133plus2.db`.

> Annotation packages (`org.Hs.eg.db`, `GO.db`, `hgu219.db`) are source-only and require a
> compiler toolchain: install **Rtools45** and set `RTOOLS45_HOME`.

**Python 3.11** (figures only): see `environment.yml`.

```bash
mamba env create -f environment.yml
```

> On Windows, `scipy.linalg` may crash silently with the default MKL build. If so, switch BLAS:
> `mamba install -n bio "libblas=*=*openblas" "libcblas=*=*openblas" "liblapack=*=*openblas"`.

---

## Quick start

```bash
git clone <this repo> && cd <repo>

# 1. download data (see above) into ./data
# 2. install packages
Rscript install_R_packages.R

# 3. run everything
Rscript run_all.R
```

`run_all.R` executes the pipeline in order and writes to `results/` and `figures/`.
Individual steps can be run separately; each script resolves the project root from the
`SEPSIS_PROJ_ROOT` environment variable, or from the working directory if unset:

```bash
export SEPSIS_PROJ_ROOT=/path/to/repo    # optional
Rscript scripts/R/01_prepare.R
```

### Step order

| # | Script | Produces |
|---|---|---|
| 1 | `01_prepare.R` | expression matrix + phenotype (GSE65682) |
| 2 | `02_cluster_validate.R` | subtypes, KM, Cox |
| 3 | `03_immune.R` | MCPcounter / ESTIMATE by subtype |
| 4 | `04_enrich.R` | differential expression, GO/KEGG |
| 5 | `05_signature.R` → `06_final_panel.R` → `08_finalize_glm.R` | 11-gene panel |
| 6 | `09_parse_gse95233.R` → `10_external_validation.R` | external validation 1 |
| 7 | `11_gse57065_validation.R` | external validation 2 |
| 8 | `12_recalibration.R`, `13_combined_model.R` | recalibration |
| 9 | `14_expand_lodo.R`, `15_subtype_panel_expand.R` | falsification analyses |
| 10 | `36_english_figures.R`, `32_fig5.R`, `33_fig2.R`, `44_fix_f3b.R` | figures |
| 11 | `31_fig1_workflow.py`, `34_compose_figs.py` | figure 1 and panel composition |

---


### Print-grade figure scripts

Figures are generated at final journal size (170 mm width) and exported at 600 dpi:

- `70_rebuild_figs_hi.R` — Figures 2–4
- `71_rebuild_fig356.R` — Figures 3, 5 and 6
- `72_fig1_print.py` — Figure 1 (matplotlib)
- `73_additional_file1.R` — Additional file 1 (consensus clustering supplement)

## Reproducibility notes

- Random seeds are fixed: **2026** for model fitting, **123** for clustering.
- Cross-validation folds are stratified by class and generated explicitly (`foldid`), so results are
  reproducible without relying on global RNG state.
- Consensus clustering uses 500 resamples (discovery) and 200 (external cohorts).
- Expression is standardized **within cohort** (gene-wise z-scores). ComBat is deliberately not used,
  because pooling samples across cohorts would leak validation data into training.

---

## Important caveats (please read before reusing the score)

1. The internal AUC of 0.990 is **largely circular**: the C3 label was derived from the same expression
   matrix used to train and test the classifier. The external estimate (0.69) is the one to trust.
2. The score measures a **relative axis inside sepsis**, not a distance from health. Healthy volunteers
   score *higher* on the axis than septic patients, because severe sepsis mobilises immature granulocytes.
   **Do not use it to diagnose sepsis.**
3. All data are microarray-based. Transferring the coefficients to qPCR requires conversion to ΔCt and
   local recalibration of the intercept.
4. Both external cohorts are small (51 and 28 patients). Confidence intervals around external AUCs are
   wide; the study addresses the presence or absence of transportability, not its precise magnitude.

---

## Citation

If you use this code, please cite the manuscript (details to be added upon publication).

## License

MIT — see `LICENSE`.

## Contact

[Corresponding author, email]
