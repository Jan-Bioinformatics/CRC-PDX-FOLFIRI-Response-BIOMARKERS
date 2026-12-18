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

2. **Arm II — Within-Arm Responder Stratification (`Long_Response_PR_vs_PD.R`):**  
   Evaluated cross-sectional `PR vs. PD` differences independently within **Placebo**, **24-hour**, and **6-week** cohorts (`~ Response`), confirming that the secretory resistance signature persisted from untreated Placebo through 6 weeks of continuous drug exposure.
3. **Arm III — Treatment $\times$ Response Interaction (`Long_Interaction_Placebo_vs_6wks.R`):**  
   Tested whether longitudinal transcriptional trajectories from **Placebo to 6 weeks** (`n = 39`; `13` PR, `26` PD) diverged between responders and non-responders (`~ Response + Treatment + Response:Treatment`). Identified **9 significant interaction genes** (`8` increasing more in PR, `1` decreasing more in PR; $P_{\text{adj}} < 0.05$, after excluding `HBA2`). *(Note: `24 h vs. 6 weeks` had only `n = 2` PR models and was excluded from interaction fitting due to insufficient statistical power.)*

![Treatment x Response Interaction Genes](figures/fig18_interaction_genes.png)
*Figure 4: Trajectory of the 9 significant Treatment × Response interaction genes (8 increasing, 1 decreasing in PR vs. PD) from Placebo to 6 weeks (excluding HBA2).*

---

## 7. Multi-Method Functional Consensus & Regulon Inference
Rather than relying on single-method enrichment, pathway shifts were validated using a **Dual-GSEA Consensus** combining pre-ranked GSEA (`clusterProfiler`, Wald statistic ranking, `10,000–100,000` permutations) with single-sample ssGSEA (`GSVA`, Wilcoxon rank-sum test on difference-in-differences $\Delta\Delta = (6\text{w} - \text{Placebo})_{\text{PR}} - (6\text{w} - \text{Placebo})_{\text{PD}}$, BH $P_{\text{adj}} < 0.05$). Zero consensus pathways showed conflicting directions across methods.

### Table 4: Consensus Pathway & Transcription Factor Activity Summary

| Biological Axis | Dual-GSEA Consensus (`GSEA` NES & `ssGSEA` $\Delta\Delta$) | Key Regulons (`DoRothEA` A–C / `decoupleR` ULM) | Trajectory & Clinical Meaning |
| :--- | :--- | :--- | :--- |
| **Secretory Differentiation** | Enriched in **PD** across baseline & longitudinal arms | **`KLF5`** (Activated in PD) | Pre-existing goblet/secretory cell state confers intrinsic resistance to FOLFIRI. |
| **Cell Cycle & DNA Replication** | Strongly suppressed in **PR** (`E2F Targets`, `G2M Checkpoint`, `MYC Targets`, `DNA Repair`) | **`E2F` family, `MYC`** (Repressed at 6w in PR) | Baseline hyper-proliferation sensitizes tumours to replication fork collapse under 5-FU/SN-38. |
| **Ribosome Biogenesis** | Suppressed in **PR** (`Ribosomal` / translation programmes) | — | Aligns with FUTP misincorporation into nascent rRNA and nucleolar stress. |
| **Inflammatory & Hippo Signalling** | Divergent acute vs. chronic shifts (`Interferon`, `ECM` pathways) | **`TEAD` family** (Reverses direction over time) | Acute 24 h stress signalling inverts by 6 weeks, reflecting non-genetic adaptation. |
| **Classical Drug Targets & Subtypes** | **Non-significant** (`TYMS`, `DPYD`, `TOP1`; `CMS` $p=0.078$, `CRIS` $p=0.135$) | — | Tumour cell-state plasticity outperforms single-gene pharmacology and bulk subtypes. |

![Dual-GSEA Consensus Scatter Plot](figures/supp_fig30_dual_gsea_consensus.png)
*Figure 5: Concordance between pre-ranked GSEA NES and single-sample ssGSEA difference-in-differences (ΔΔ) confirming suppression of E2F, G2M, MYC, and DNA repair programmes in responders.*

---

## 8. Author's Technical & Analytical Contribution
While xenograft generation, sequencing, and upstream host–graft read separation (`Xenome`) were performed by the Candiolo Cancer Institute biobank, **I independently designed, implemented, and validated the entire downstream statistical and bioinformatic framework** from raw count matrices and clinical metadata through to biological interpretation:

* **End-to-End Modular Pipeline Architecture:** Engineered four self-contained, reproducible R/Bioconductor scripts (`Baseline_PR_vs_PD.R`, `Long_overall_timepoint.R`, `Long_Response_PR_vs_PD.R`, and `Long_Interaction_Placebo_vs_6wks.R`) featuring centralized parameter configuration, automated sample alignment, and documented version control (`sessionInfo()`).
* **Statistical Benchmarking & Bias Mitigation:** Diagnosed severe sequencing batch confounding (`Batch 3` containing `0` PR models) using `PERMANOVA` and `betadisper`, and systematically benchmarked `ComBat-seq` against linear covariates and `limma` to select an integer-preserving correction method suited for negative-binomial modeling.
* **Multi-Method Triangulation Framework:** Built a custom **Dual-GSEA Consensus** workflow pairing pre-ranked GSEA (`clusterProfiler`) with single-sample ssGSEA difference-in-differences (`GSVA`) and transcription factor regulon inference (`DoRothEA`/`CollecTRI` via `decoupleR`) to eliminate single-method false positives.
* **Rigorous Data Hygiene & Sensitivity Auditing:** Executed Cook’s distance outlier checks, low-depth library sensitivity re-fits in FFPE Quant-Seq cohorts, and biological artefact screening—identifying and excluding `HBA2` blood contamination before drawing clinical conclusions.

---

## 9. Clinical & Translational Takeaways
1. **Multi-Gene Cell-State Signatures Outperform Single-Gene Pharmacology:** Conventional single-gene metabolic markers (`TYMS`, `DPYD`, `TOP1`) and bulk molecular subtypes (`CMS`, `CRIS`) failed to stratify FOLFIRI response. Screening patients prior to therapy for a **secretory epithelial cell-state signature (`KLF5` regulon; `REG4`, `MUC2`, `TFF3`)** offers a stronger predictive biomarker panel to identify intrinsically resistant tumours upfront.
2. **Baseline Proliferative Drive Identifies Optimal Cytotoxic Responders:** Tumours with elevated baseline `IGF2` and active `E2F`/`MYC` cell-cycle programmes undergo rapid replication collapse under FOLFIRI, helping prioritize standard FOLFIRI for patients most likely to achieve deep tumour shrinkage (`>50%` PR) without unnecessary exposure to more toxic triplet regimens (`FOLFOXIRI`).
3. **Biopsy Timing Dictates Biomarker Validity in Adaptive Resistance:** Because acute 24-hour stress pathways (Interferon and Hippo–`TEAD` signalling) invert by 6 weeks, clinical trials evaluating pharmacodynamic biomarkers should incorporate **paired longitudinal sampling** (baseline, acute, and sustained windows) to capture non-genetic tumour adaptation.
4. **Rational Combination Targets for Refractory mCRC:** The persistence of `KLF5`-driven secretory differentiation and late Hippo–`TEAD` remodelling in progressing tumours provides a mechanistic rationale for testing **combination regimens pairing FOLFIRI with `TEAD` inhibitors or differentiation-modulating agents** to overcome chemoresistance.

---

## 10. Visual Evidence Index (`figures/`)
All summary visualizations from the dissertation are stored in `./figures/` and embedded throughout this report:

* `figures/fig5_study_design.png` — **Cohort Derivation & Study Architecture:** Split from `599` unique CRC patients into cross-sectional baseline (`n = 54`) and longitudinal FFPE Quant-Seq (`n = 188`) arms.
* `figures/fig6_bioinformatic_workflow.png` — **End-to-End R/Bioconductor Pipeline:** Host–graft read separation (`Xenome`), `ComBat-seq` batch correction, `DESeq2`/`glmGamPoi` modeling, dual-GSEA consensus, and `DoRothEA` TF inference.
* `figures/fig7_waterfall_sankey.png` — **Tumour Volume Waterfall & Longitudinal Trajectory:** `+35%` (PD) and `-50%` (PR) classification thresholds and week-3 sacrifice of `21` rapidly progressing PD models.
* `figures/fig18_interaction_genes.png` — **Treatment $\times$ Response Interaction Genes:** The `8` upregulated and `1` downregulated response-specific trajectory genes (`Placebo` vs. `6 weeks`).
* `figures/supp_fig30_dual_gsea_consensus.png` — **Dual-GSEA Consensus Scatter Plot (`Placebo → 6 Weeks`):** Concordance between interaction GSEA NES and ssGSEA $\Delta\Delta$ scores across Hallmark, KEGG, and GO gene sets.

---

## 11. Study Limitations & Future Directions
1. **Week-3 Survival Selection Bias:** Twenty-one rapidly progressing PD animals were sacrificed at week 3 due to tumour burden, enriching the 6-week cohort (`n = 48`) for slower-growing, treatment-tolerant tumours.
2. **Immunodeficient Host Environment:** Subcutaneous engraftment in NOD/SCID mice lacks adaptive immune surveillance (`T`/`B` cells), preventing assessment of chemotherapy-induced immunogenic cell death.
3. **Sample Size Constraints in Acute Arms:** The 24-hour longitudinal arm contained fewer PR models (`n = 5` in `Placebo vs. 24 h`; `n = 2` in `24 h vs. 6 weeks`), requiring validation in larger clinical biopsy cohorts.
4. **Translational Next Steps:** Validate the `KLF5` secretory signature and `IGF2`/cell-cycle collapse axis in independent human mCRC clinical trial cohorts (e.g., `FOCUS` or `TRIBE`) and evaluate combination strategies pairing FOLFIRI with `TEAD` or secretory-lineage inhibitors.

---

## 12. Citation
> Kaverimane Umesh, J. (2026). *Characterising Transcriptomic Determinants of FOLFIRI/5-FU Response in Colorectal Cancer using Patient-Derived Xenograft Models*. MSc Dissertation, School of Medicine, Dentistry and Biomedical Sciences, Queen's University Belfast.
