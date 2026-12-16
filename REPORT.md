# Technical Analytical Report: Transcriptomic Determinants of FOLFIRI/5-FU Response in Colorectal Cancer PDX Models

**Author:** Dr. Janmita Kaverimane Umesh, PharmD, MSc (Bioinformatics and Computational Genomics)  
**Institution:** School of Medicine, Dentistry and Biomedical Sciences, Queen's University Belfast (2026)  
**Supervision:** Prof. Simon McDade & Dr. Betsy Sheena Cherian  
**Code Repository:** [`CRC-PDX-FOLFIRI-Response-BIOMARKERS`](https://github.com)

---

## 1. Executive Summary
FOLFIRI (folinic acid, 5-fluorouracil, and irinotecan) is a cornerstone first-line regimen for metastatic colorectal cancer (mCRC), yet nearly 50% of patients fail to respond. Because single-gene pharmacological markers (`TYMS`, `DPYD`, `TOP1`) poorly predict clinical benefit, this study integrated **cross-sectional baseline** (`n = 54`) and **longitudinal time-series** (`n = 188`) transcriptomics from the XENTURION patient-derived xenograft (PDX) biobank (`NCT03347318`) to distinguish pre-existing resistance from treatment-induced adaptation.

**Core Analytical Conclusions:**
1. **Intrinsic Resistance Is Marked by a Pre-Existing Secretory State:** Non-responding models (**Progressive Disease, PD**) exhibited a persistent secretory epithelial programme (`REG4`, `MUC2`, `TFF3`) governed by `KLF5` transcription factor activity prior to treatment and across all exposure windows.
2. **Treatment Response Is Defined by Proliferative Collapse:** Responding models (**Partial Response, PR**) displayed elevated baseline proliferation (`IGF2` overexpression) followed by coordinated suppression of `E2F`- and `MYC`-driven cell-cycle (`G2M` checkpoint) and DNA repair programmes after 6 weeks of therapy, whereas resistant models sustained proliferation.
3. **Dynamic Signalling Reversal Over Time:** Interferon and Hippo–`TEAD` signalling reversed direction between acute (24 h) and sustained (6-week) exposure, demonstrating why single-timepoint profiling misses adaptive therapeutic trajectories.

---

## 2. Study Architecture, Cohort Derivation & Batch Structure
Human mCRC liver-metastasis specimens were implanted into NOD/SCID hosts and stratified by **Percentage Tumour Volume Change (PTVC)** into **Partial Response (PR; >50% volume reduction)**, **Progressive Disease (PD; >35% volume increase)**, and **Stable Disease (SD; intermediate growth kinetics)**.

### Table 1: Cohort Sample Attrition & Response Stratification

| Study Arm & Platform | Evaluation Window | Total Biobank / QC Cohort | PR (Responders) | PD (Non-Responders) | SD (Excluded) | Primary Binary Cohort (`PR vs. PD`) | Median PTVC |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Baseline (Fresh-Frozen Bulk RNA-seq)** | **3 Weeks** (Early sensitivity) | 85 (+8 rep.) | 9 | 45 | 38 | **`n = 54`** | `+79.5%` |
| **Baseline (Fresh-Frozen Bulk RNA-seq)** | **6 Weeks** (Definitive endpoint) | 64 (+5 rep.) | 25 | 23 | 21 | **`n = 48`** | `-51.8%` |
| **Baseline (Fresh-Frozen Bulk RNA-seq)** | **3–6 Week Average** (Cumulative) | 85 | 15 | 39 | 38 | **`n = 54`** | `+60.6%` |
| **Longitudinal (FFPE 3′ Quant-Seq)** | **Placebo / 24 h / 6 Weeks** | 188 QC-passed | — | — | — | **Paired & Interaction Arms** | — |
| **Longitudinal Interaction Subset** | **Placebo vs. 24 h** (Matched) | — | 5 | 14 | — | **`n = 19`** | — |
| **Longitudinal Interaction Subset** | **Placebo vs. 6 Weeks** (Matched) | — | 13 | 26 | — | **`n = 39`** | — |
| **Longitudinal Interaction Subset** | **24 h vs. 6 Weeks** (Matched) | — | 2 | 15 | — | **`n = 17`** *(underpowered)* | — |

### Table 2: Sequencing Batch Imbalance Across Baseline Windows
Baseline libraries were sequenced across five batches with severe class imbalance—specifically **Batch 3**, which contained only `1–2` samples and `0` PR models:

| Evaluation Window | Group | Batch 1 | Batch 2 | Batch 3 | Batch 4 | Batch 5 | Total (`PR vs. PD`) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **3 Weeks** | PD / PR | 13 / 2 | 9 / 2 | 2 / 0 | 16 / 4 | 5 / 1 | **45 / 9 (`n = 54`)** |
| **6 Weeks** | PD / PR | 6 / 7 | 5 / 10 | 1 / 0 | 7 / 8 | 4 / 0 | **23 / 25 (`n = 48`)** |
| **3–6 Week Average** | PD / PR | 12 / 5 | 8 / 3 | 2 / 0 | 12 / 7 | 5 / 0 | **39 / 15 (`n = 54`)** |

---

## 3. Methodological Rationale & Statistical Modeling Decisions
To ensure analytical rigour under real-world preclinical constraints, three key statistical design decisions were benchmarked and justified:

1. **Selection of `ComBat-seq` Over Linear Covariate Adjustment:**  
   Prior to correction, sequencing batch explained **3–5× more multivariate variance** (`PERMANOVA` $R^2 = 10.7\text{--}11.8\%$, $p \leq 0.005$) than treatment response ($R^2 = 2.4\text{--}3.7\%$, $p = 0.002\text{--}0.050$), with heterogeneous batch dispersion (`betadisper` $p \leq 0.017$) driven by Batch 3. We benchmarked `ComBat-seq` (`sva v3.60.0`) against a `DESeq2` batch-covariate model (`~ batch + Response`) and `limma::removeBatchEffect()`. While `limma` removes variance by construction on transformed values and linear covariates struggle with empty batch cells (`0` PR models in Batch 3), **`ComBat-seq` adjusted integer counts directly within a negative-binomial framework**. Post-correction, batch variance dropped to non-significant levels ($R^2 = 7.0\text{--}7.7\%$, $p \geq 0.38$) while preserving biological response variance at 6 weeks ($R^2 = 3.8\%$, $p = 0.001$) and the 3–6 week average ($R^2 = 2.9\%$, $p = 0.010$).
2. **Exclusion of Stable Disease (SD) from Binary Contrasts:**  
   SD models (`n = 38` at 3 weeks; `n = 21` at 6 weeks) represent threshold-dependent growth kinetics and transcriptionally intermediate states rather than a distinct biological mechanism. Excluding SD prevented dilution of differential expression signal between definitive responders (`PR`) and progressors (`PD`).
3. **Tumour-Intrinsic `CRIS` vs. Stromal `CMS` Subtyping in Xenografts:**  
   Because human tumour stroma is replaced by murine stroma in PDX hosts, Consensus Molecular Subtype (`CMS`) classification left **39% (`21/54`) of models unclassified** and assigned only 2 models to stromal `CMS4`. Tumour-intrinsic `CRIS` subtyping classified **100% (`54/54`) of models**, and Fisher's exact tests confirmed neither `CMS` ($p = 0.078$) nor `CRIS` ($p = 0.135$) confounded PR vs. PD groupings.

---

## 4. Data Hygiene, Quality Control & Sensitivity Validation
* **Upstream Host–Graft Read Deconvolution:** Using `Xenome v1.0.0`, human tumour reads (`GRCh38`) were separated from host murine stromal reads (`mm10`) across both fresh-frozen bulk RNA-seq and degraded FFPE 3′ Quant-Seq libraries.
* **Low-Count Filtering & Reproducibility:** Genes with `<10` total reads across retained samples were filtered out, leaving `28,881–29,686` expressed genes across baseline windows. Fixed random seeds (`set.seed()`) and full `sessionInfo()` logs were enforced across all stochastic permutations (`DESeq2`, `GSEA`, `ssGSEA`).
* **Low-Depth Sequencing Sensitivity Audits (`Long_overall_timepoint.R`):** Because FFPE 3′ Quant-Seq libraries vary in sequencing depth, paired longitudinal models were re-fitted after removing low-depth outlier libraries, confirming high rank-order concordance (Spearman $\rho$) and DEG overlap before biological interpretation.
* **Artefact Filtering (`HBA2`):** In the `Placebo vs. 6 weeks` interaction model, `HBA2` (haemoglobin subunit alpha 2) passed statistical thresholds but was explicitly flagged and excluded from biological interpretation as a probable murine/human blood-contamination artefact.

---

## 5. Part A Results: Cross-Sectional Baseline Predictors (`PR vs. PD`)
Differential expression was evaluated on `ComBat-seq`-adjusted counts using `DESeq2 v1.52.0` (`~ Response`, reference = `PD`, Benjamini–Hochberg $P_{\text{adj}} < 0.05$, $|\log_2\text{FC}| \geq 0.585$ / 1.5-fold change):

### Table 3: Cross-Sectional Differential Gene Expression Summary

| Evaluation Window | Total DEGs ($P_{\text{adj}} < 0.05$) | Upregulated in PR (Sensitive) | Upregulated in PD (Resistant) | Key Representative Biomarkers |
| :--- | :---: | :---: | :---: | :--- |
| **3 Weeks (`n = 54`)** | **51** | 9 | 42 | **PD:** `NKX2-1`, `PRSS21`, `CD109` \| **PR:** `SCRT1`, `AL450405.1` |
| **6 Weeks (`n = 48`)** | **204** | 71 | 133 | **PD:** `TFF1`, `PRKCG`, `PTGER2` \| **PR:** `IGF2`, `IGF2-AS` |
| **3–6 Week Average (`n = 54`)** | **247** | 54 | 193 | **PD:** `PRSS21`, `GABRB3`, `REG4`, `MUC2`, `TFF3` \| **PR:** `IGF2` |

* **Biological Interpretation:** Across all windows, `PRSS21` and `GABRB3` acted as extreme expression outliers in resistant tumours alongside goblet/secretory lineage markers (`REG4`, `MUC2`, `TFF3`), whereas `IGF2` marked baseline proliferative drive in sensitive tumours.

---

## 6. Part B Results: Longitudinal Treatment Dynamics
To separate baseline inter-tumour variation from drug-induced transcriptional remodelling, `188` FFPE 3′ Quant-Seq profiles were analysed across three sequential longitudinal models:

1. **Arm I — Response-Independent Treatment Effect (`Long_overall_timepoint.R`):**  
   Fitted paired within-model negative-binomial GLMs (`~ Case_ID + Treatment` via `glmGamPoi`) comparing **24 h vs. Placebo**, **6 weeks vs. Placebo**, and **6 weeks vs. 24 h**. FOLFIRI triggered an acute stress and inflammatory signature at 24 hours that transitioned into sustained extracellular matrix (ECM) and metabolic remodelling by 6 weeks.
