# Technical Analytical Report: FOLFIRI Response in mCRC PDX Models

## 1. Cohort Summary & Sample Attrition
Upstream sequencing reads from fresh-frozen (baseline) and FFPE 3' Quant-Seq (longitudinal) xenografts were separated into human (`GRCh38`) and murine (`mm10`) components using `Xenome v1.0.0`. Genes with `<10` total counts were filtered out, retaining `28,881–29,686` genes across baseline windows.

* **Baseline 3-Week Window:** `54` models (`9` PR, `45` PD; median PTVC `+79.5%`; `38` SD excluded).
* **Baseline 6-Week Window:** `48` models (`25` PR, `23` PD; median PTVC `-51.8%`; `21` SD excluded).
* **Baseline 3–6 Week Average:** `54` models (`15` PR, `39` PD; median PTVC `+60.6%`; `38` SD excluded).
* **Longitudinal Cohort:** `188` QC-passed samples across Placebo, 24 h, and 6 weeks, yielding matched interaction cohorts for Placebo vs. 24 h (`n = 19`; `5` PR, `14` PD) and Placebo vs. 6 weeks (`n = 39`; `13` PR, `26` PD).

## 2. Batch Correction & Subtype Benchmarking
* **Multivariate Variance (`PERMANOVA`):** Prior to correction, sequencing batch explained `10.7–11.8%` of variance ($p \leq 0.005$) versus `2.4–3.7%` for response. Post-`ComBat-seq`, batch variance dropped to `7.0–7.7%` ($p \geq 0.38$) while preserving response signal at 6 weeks ($R^2 = 3.8\%$, $p = 0.001$) and 3–6 weeks ($R^2 = 2.9\%$, $p = 0.010$).
* **Molecular Subtypes:** Fisher's exact tests confirmed neither CMS ($p = 0.078$) nor CRIS ($p = 0.135$) significantly confounded PR vs. PD groupings.

## 3. Differential Expression & Pathway Consensus
Using `DESeq2` ($P_{\text{adj}} < 0.05$, $|\log_2\text{FC}| \geq 0.585$):
* **3 Weeks (`51` DEGs):** `42` upregulated in PD (`NKX2-1`, `PRSS21`, `CD109`); `9` upregulated in PR (`SCRT1`, `AL450405.1`).
* **6 Weeks (`204` DEGs):** `133` upregulated in PD (`TFF1`, `PRKCG`, `PTGER2`); `71` upregulated in PR (`IGF2`, `IGF2-AS`).
* **3–6 Week Average (`247` DEGs):** `193` upregulated in PD (`PRSS21`, `GABRB3`, `REG4`, `MUC2`, `TFF3`); `54` upregulated in PR (`IGF2`).
* **Longitudinal Interaction (`Placebo → 6 Weeks`):** Identified `9` interaction genes (`8` increasing more in PR, `1` decreasing more in PR; `HBA2` excluded as contamination). Dual-consensus GSEA and ssGSEA confirmed coordinated suppression of `E2F` targets, `G2M` checkpoint, `MYC` targets, DNA repair, and ribosomal pathways exclusively in responders.

## 4. Translational Takeaways
1. **Cell-State Over Single-Gene Biomarkers:** Pre-existing secretory differentiation (`KLF5` regulon) drives intrinsic FOLFIRI resistance, whereas baseline proliferative drive (`IGF2`) sensitizes tumours to replication collapse.
2. **Dynamic Therapeutic Windows:** Acute (24 h) stress responses (Interferon, Hippo–`TEAD`) invert by 6 weeks, demonstrating why single-timepoint biopsies miss adaptive resistance trajectories.
