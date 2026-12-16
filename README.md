# Transcriptomic Determinants of FOLFIRI / 5-FU Response in Colorectal Cancer PDX Models

**MSc Dissertation Repository** | (Bioinformatics and Computational Genomics) Queen's University Belfast (2026)  
  
**Full Analytical Findings:** See [`REPORT.md`](./REPORT.md) for detailed statistical tables, pathway consensus results, and biological conclusions.

## Project Overview
FOLFIRI (5-fluorouracil, leucovorin, irinotecan) is a backbone therapy for metastatic colorectal cancer (mCRC), yet nearly half of patients fail first-line treatment. This project analyses bulk RNA-seq profiles from the XENTURION PDX biobank (`NCT03347318`) across two complementary study arms to determine whether drug resistance is pre-existing or acquired under treatment pressure:

1. **Cross-Sectional Baseline Arm (`Baseline_PR_vs_PD.R`):** Compares untreated tumours classified by Percentage Tumour Volume Change (PTVC) into **Partial Response (PR; >50% shrinkage)** vs. **Progressive Disease (PD; >35% growth)** across 3-week (`n = 54`), 6-week (`n = 48`), and 3–6 week average (`n = 54`) windows (excluding intermediate Stable Disease models).
2. **Longitudinal Arm (`Long_*.R`):** Tracks `188` quality-filtered FFPE 3' Quant-Seq samples across **Placebo**, **24 hours**, and **6 weeks** of treatment to isolate drug-induced transcriptional remodelling and response-specific trajectories (`Treatment × Response` interaction).

## Headline Findings
* **Batch Correction Validation:** `ComBat-seq` eliminated technical variance across 5 imbalanced sequencing batches (reducing PERMANOVA $R^2$ from `10.7–11.8%`, $p \leq 0.005$, to non-significant `7.0–7.7%`, $p \geq 0.38$) while preserving biological response signal.
* **Pre-Existing Secretory Identity Marks Resistance (PD):** Non-responding models exhibited a baseline secretory epithelial programme (`REG4`, `MUC2`, `TFF3`) driven by `KLF5` transcription factor activity that persisted throughout therapy (`51` DEGs at 3w; `204` at 6w; `247` at 3–6w average; $P_{\text{adj}} < 0.05$, $|\log_2\text{FC}| \geq 0.585$).
* **Proliferative Collapse Defines Response (PR):** Responding models showed high baseline proliferation (`IGF2` overexpression) followed by treatment-induced collapse of `E2F`, `MYC`, `G2M` checkpoint, and DNA repair programmes by 6 weeks, whereas resistant tumours maintained proliferation.
* **Temporal Reversal & Negative Controls:** Interferon and Hippo–`TEAD` signalling reversed direction between acute (24 h) and sustained (6w) exposure, while classical drug-metabolism genes (`TYMS`, `DPYD`, `TOP1`) and CMS/CRIS molecular subtypes ($p > 0.07$) did not stratify response.



## Repository contents

| Script | Analysis | Design formula |
|---|---|---|
| `Baseline_PR_vs_PD.R` | Baseline PR vs PD (with SD as context) | `~ Response` |
| `Long_overall_timepoint.R` | Treatment effect over time: 24h vs Placebo, 6wks vs Placebo, 6wks vs 24h | `~ Case_ID + Treatment` (paired) |
| `Long_Response_PR_vs_PD.R` | PR vs PD within each arm: Placebo, 24h, 6wks | `~ Response_3_6wk` (unpaired) |
| `Long_Interaction_Placebo_vs_6wks.R` | Does the Placebo → 6wks change differ between PR and PD? | `~ Response + Treatment + Response:Treatment` |

### Suggested run order

1. `Baseline_PR_vs_PD.R`. This runs on its own and has no dependency on the other scripts.
2. `Long_overall_timepoint.R`
3. `Long_Response_PR_vs_PD.R`
4. `Long_Interaction_Placebo_vs_6wks.R` (run last, as planned in the study design)

Each longitudinal script reads the same counts and metadata files, so scripts 2–4 do not depend on each other's outputs.

---

## Workflow at a glance

Every script follows the same layout:

```
Header           purpose, workflow, inputs, outputs
0. Setup         libraries, project paths
1. Config        every threshold / parameter in one place
2. Load data     counts + metadata, sample alignment
3. Resources     MSigDB gene sets, DoRothEA / CollecTRI regulons
4. Helpers       reusable, documented functions
5+ Steps         analysis in numbered steps
Last             sessionInfo()
```

### Methods used

| Step | Method | Package |
|---|---|---|
| Batch correction (baseline) | ComBat-seq on raw counts | `sva` |
| Differential expression | Negative-binomial GLM, Wald test, BH-adjusted | `DESeq2` (`glmGamPoi` for paired models) |
| LFC shrinkage (baseline) | apeglm | `apeglm` |
| Sample QC | VST + PCA, Cook's distance, library-size sensitivity re-fits | `DESeq2` |
| Global structure (baseline) | PERMANOVA, PERMDISP, NMDS | `vegan` |
| Pre-ranked GSEA | Wald statistic ranking; Hallmark, KEGG (legacy), GO (C5), C6 | `clusterProfiler`, `msigdbr` |
| Over-representation | Hypergeometric test of DEGs | `clusterProfiler::enricher` |
| Single-sample scores | ssGSEA + Wilcoxon / Kruskal-Wallis | `GSVA` |
| Dual GSEA consensus | Pre-ranked NES vs ssGSEA delta / difference-in-differences | custom |
| TF activity | Univariate linear model on DoRothEA (A/B/C) and CollecTRI regulons | `decoupleR`, `dorothea` |
| Gene-level validation | edgeR TMM log2CPM boxplots | `edgeR` |
| Subtype context | CMS / CRIS association, Fisher's exact test (descriptive only) | base R |

---

## Conventions

- **Direction:** a positive log2FC, NES, ssGSEA delta or TF score means **higher in the first-named group** (PR in response analyses; the later timepoint in treatment analyses). PD and Placebo are the reference levels.
- **Main thresholds:**
  - DEGs: `padj < 0.05` and `|log2FC| > 0.585` (1.5-fold); the interaction model uses `|log2FC| > 1`.
  - Pre-filter: genes with ≥ 10 total reads.
  - Pathways and TFs: BH-adjusted `p < 0.05` unless stated in the script header.
- **Seed:** `set.seed(123)` is used throughout for reproducibility.
- **IDs:**
  - `Case_ID` (e.g. `CRC0081`) identifies the patient / PDX model line.
  - The full sample barcode (e.g. `CRC0081LMX0B02202TUMFF0100`) identifies the individual specimen.

---

## Expected project structure

The scripts use relative paths from a project root (set with `setwd()` at the top of each script):

```
PDX_PROJECT/
├── 0_data/
│   ├── PDX_Baseline/
│   │   ├── counts/raw/        GEX_raw_counts_Human.csv, selected_metadata.csv
│   │   ├── clinical_data/     clinical_data.xlsx
│   │   └── annotations/       CMS.csv, CRIS.csv, YA_DTP_signatures.xlsx
│   └── PDX_Longitudinal/
│       └── counts/            CRC_graft_raw_counts_matrix_12022024.csv,
│                              Complete_GraftCRC_colData_19022024.csv
├── 2_pipelines/               fitted DESeq2 objects (.rds), full DE tables
└── 3_output/                  figures and result tables (created by the scripts)
```

To run on another machine, edit the `setwd()` line and the path constants in **Section 0** of each script. Nothing else needs changing.

---

## Requirements

- **R:** ≥ 4.3
- **Bioconductor:** `DESeq2`, `glmGamPoi`, `apeglm`, `sva`, `edgeR`, `clusterProfiler`, `enrichplot`, `GSVA`, `decoupleR`, `dorothea`, `ComplexHeatmap`
- **CRAN:** `tidyverse`, `msigdbr`, `ggrepel`, `ggpubr`, `patchwork`, `circlize`, `matrixStats`, `vegan`, `readxl`, `scales`, `tidygraph`, `ggraph`

The longitudinal scripts contain an `INSTALL_PACKAGES` switch for a first-time setup. Exact package versions are printed by `sessionInfo()` at the end of every script.

---
## Methodological Limitations & Caveats
* **Week-3 Survival Selection:** Twenty-one rapidly progressing PD models were sacrificed at week 3 due to tumour burden, enriching the 6-week window (`n = 48`) for treatment-tolerant models.
* **Cohort & Batch Imbalance:** Batch 3 contained only 1–2 samples (`0` PR models), motivating negative-binomial count adjustment via `ComBat-seq`. The 24 h vs. 6-week interaction arm (`n = 2` PR) was underpowered and excluded from formal interaction fitting.
* **Preclinical Model Constraints:** Immunodeficient NOD/SCID hosts lack adaptive immunity, and murine stromal replacement left 39% of models CMS-unclassified (making tumour-intrinsic CRIS subtyping more reliable). `HBA2` was flagged in the interaction model and excluded as a probable blood-contamination artefact.

---

## Data Availability & Citation
Raw counts and clinical metadata belong to the Candiolo Cancer Institute mCRC biobank (`NCT03347318`) and are not publicly distributed.  
**Citation:** Kaverimane Umesh, J. (2026). *Characterising Transcriptomic Determinants of FOLFIRI/5-FU Response in Colorectal Cancer using Patient-Derived Xenograft Models*. MSc Dissertation, Queen's University Belfast.

---

## Author

**Dr Janmita Kaverimane Umesh**, MSc Bioinformatics and Computational Genomics, Queen's University Belfast

- GitHub: [Jan-Bioinformatics](https://github.com/Jan-Bioinformatics)
- LinkedIn: [dr-k-u-janmita](www.linkedin.com/in/dr-janmita-kaverimane-umesh-3393a431a)
