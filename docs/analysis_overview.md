# Analysis overview

A one-page map of what each script does and which manuscript item it produces.

---

## Pipeline logic

```
GSE65682 (discovery, n=263)
    │  consensus clustering, k=4
    ▼
C1 C2 C3 C4  ──> C3 = poorest prognosis (38.2% 28-day mortality; HR 2.83)
    │
    │  lasso (11 genes) → Firth logistic
    ▼
11-gene score ──┬── locked external validation ──> GSE95233 (AUC 0.690), GSE57065 (AUC 0.638)
                ├── recalibration ──────────────> Brier ↓, AUC unchanged, slope 0.246
                ├── LODO re-selection ──────────> 0.53–0.64 (fails)
                └── panel expansion ────────────> no improvement (fails)
```

---

## Script → output map

| Script | Key output | Manuscript item |
|---|---|---|
| `01_prepare.R` | `expr_raw.rds`, `pheno.rds` | Methods 2; Table 1 |
| `02_cluster_validate.R` | subtypes, KM, Cox, PAC | Results 1–2; Figure 2A–F; Table S1 |
| `03_immune.R` | MCPcounter/ESTIMATE by subtype | Results 3; Figure 3B |
| `04_enrich.R` | DEG, GO/KEGG | Results 3 |
| `05_signature.R` | lasso path, signature | Results 5 |
| `06_final_panel.R` | 11-gene panel, 40-gene 4-class panel | Results 5; Table 2 |
| `08_finalize_glm.R` | Firth model, coefficients, threshold | Results 5; Figure 4A |
| `09_parse_gse95233.R` | external expression + phenotype | Methods 4.1 |
| `10_external_validation.R` | external AUC, de novo clusters | Results 6–7; Figures 4C, 5A–B |
| `11_gse57065_validation.R` | severity validation | Results 6–7; Figure 5C–D |
| `12_recalibration.R` | calibration slope, Brier, Brier | Results 8; Figure 6A |
| `13_combined_model.R` | gene + age + sex model | Results 12 |
| `14_expand_lodo.R` | leave-one-dataset-out AUCs | Results 9; Figure 6B |
| `15_subtype_panel_expand.R` | panel size sweep | Results 10; Figure 6C |
| `16_make_tables.R`, `45_supp_tables.R` | Tables 1, 3, S1–S3 | Tables |
| `17_check_mars.R` | Mars endotype verification | Results 4; Table S3 |
| `32_fig5.R`, `33_fig2.R`, `36_english_figures.R`, `44_fix_f3b.R` | figures | Figures 2–6 |
| `31_fig1_workflow.py`, `34_compose_figs.py` | Figure 1; panel composition | Figures 1, 3–6 |

---

## Definitions that matter

- **Discovery subset** = GSE65682 samples carrying `endotype_cohort == "discovery"` **and** a 28-day
  mortality value (n = 263). The published Mars1–4 labels are **not** used as a target anywhere;
  they are used only in `17_check_mars.R` and Table S2/S3 for post-hoc comparison.
- **C3** = the subtype with the highest 28-day mortality (38.2%), used as the positive class.
- **Threshold 0.232** = Youden index in the internal validation subset, fixed once and then applied
  unchanged to external cohorts.
- **Calibration slope** = coefficient of `glm(y ~ qlogis(p))` on the model's own linear predictor.
  It must be computed on the logit scale; computing it on z-scores gives a different and
  non-standard number.

---

## Software versions used

R 4.6.2; limma 4.0.0; ConsensusClusterPlus 1.78.0; IOBR 2.2.4; GSVA 3.0.5; clusterProfiler 4.22.1;
glmnet 5.2; pROC 1.19.1; logistf 1.26.1; survival 3.8.12; ComplexHeatmap 2.30.0; hgu219.db 3.2.3;
hgu133plus2.db 3.13.0. Python 3.11.18 with matplotlib 3.11.2 for figure assembly.
