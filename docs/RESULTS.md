# Results

Every number here is read from the tables in `results/`, and every figure is drawn from the same
tables. `bash run_all.sh` regenerates both. What changed since the first upload, and why, is in
[CHANGES.md](CHANGES.md).

---

## Step 1 — Candidate gene audit (GSE256271)

![Step 1](../figures/01_candidate_audit.png)

**Figure 1.** (a) Raw reads per sample for the ten top-ranked genes of the 2024 paper. (b) All-or-nothing
genes under the true labels and the seven other ways of swapping labels within patients; ticks show
what each library's detection rate alone predicts. (c) WNT-annotated genes in 20,000 random lists of
ten. n = 4 patients, two lesions each.

23 of the 27 genes at the authors' FDR < 0.05, and all ten top-ranked genes, are detected in all four
samples of one group and in none of the other. Their fold changes divide by zero.

| Labels | Only in non-responding | Only in responding | Total | Expected from detection rates |
|---|---:|---:|---:|---:|
| swap P3 | 2 | 36 | 38 | 26 |
| **true labels** | 4 | 22 | 26 | 23 |
| swap P2,3 | 4 | 22 | 26 | 23 |
| swap P2,4 | 19 | 6 | 25 | 24 |
| swap P4 | 21 | 1 | 22 | 22 |
| swap P2,3,4 | 14 | 2 | 16 | 22 |
| swap P3,4 | 11 | 3 | 14 | 20 |
| swap P2 | 0 | 14 | 14 | 21 |

The true labels rank **3rd of 8**, so this pattern is not distinguishable from chance dropout.

**WNT.** 2 of the ten candidates (CSNK1G3, MAML1) belong to one of 72 curated
WNT/β-catenin sets. 730 of 15,623 detected genes do
(4.7%), and random lists of ten match or beat that
8% of the time (p = 0.076). That is not significant, and it is not strong evidence
of absence either.

**What this audit does not touch.** The authors confirmed PDE4B separately, by *in situ* hybridisation on
new slides (+2.5-fold, p = 1.0 × 10⁻³, n = 4 paired biopsies), and WNT10B by immunostaining. The audit
says the sequencing alone cannot single these genes out. It does not show that they are wrong.

---

## Step 2 — Sample sheet (GSE311770)

![Step 2](../figures/02_sample_sheet.png)

**Figure 2.** (a) Position, plate and tissue of all 105 samples, recovered from the sample names.
(b) Which skin regions each of the 28 patients gave.

24 lesional, 27 perilesional, 27 non-lesional and 27 control samples, as published. The script stops if
these counts are not met.

---

## Step 3 — Differential expression (GSE311770)

![Step 3](../figures/03_differential_expression.png)

**Figure 3.** (a) Lesional against the same patient's non-lesional skin, paired edgeR model, 24 patients;
genes with a symbol only. (b) Genes at FDR < 0.05 and |log₂FC| ≥ 1 per contrast and model, against the
published counts.

| Contrast | Unpaired | Paired | Plate-adjusted | Published |
|---|---:|---:|---:|---:|
| Lesional vs control | 445 | — | 301 | 320 |
| Perilesional vs control | 133 | — | 126 | 92 |
| Non-lesional vs control | 201 | — | 110 | 124 |
| Lesional vs non-lesional | 65 | 51 | 77 | 40 |
| Lesional vs perilesional | 18 | 18 | 25 | 15 |
| Perilesional vs non-lesional | 2 | 0 | 2 | 0 |

The paired model for lesional vs non-lesional tests 13,918 of 63,140 genes. Of its
51 genes, 47 have a symbol.

- Down (39): DCT −5.80, PMEL −3.64, TRPM1 −3.59, TYRP1 −3.35, BCAN −3.23, MLANA −2.97, HBA2 −2.66, HBA1 −2.48, PCSK2 −2.16, VEPH1 −2.01, …
- Up (8): LGR6 +1.33, POSTN +1.22, GDPD2 +1.13, ANKRD20A5P +1.10, HMGN5 +1.07, SOX21-AS1 +1.04, NAT1 +1.02, OTUD1 +1.02

CXCL9, CXCL13, GZMB, TYR and HRNR are too weakly expressed to pass the filter and are **not tested** at
gene level. Step 8 scores panels on the unfiltered matrix and so includes them.

## Step 4 — Filter sensitivity

![Step 4](../figures/04_filter_sensitivity.png)

**Figure 4.** Genes called for lesional vs non-lesional under the paper's stated design, varying what the
paper does not state.

| Filter | Genes tested | QL, robust | QL | LRT |
|---|---:|---:|---:|---:|
| filterByExpr, default (used in step 3) | 13,918 | 51 | 51 | 56 |
| filterByExpr, min.count = 5 | 16,043 | 82 | 83 | 90 |
| CPM > 1 in ≥ 12 | 18,131 | 136 | 135 | 145 |
| CPM > 0.5 in ≥ 6 | 23,210 | 178 | 178 | 197 |
| none | 38,810 | 155 | 121 | 149 |

Range 51–197. **No combination reaches the published 40.** The filter moves the count most.
Robust dispersion changes it by at most 1 gene once any filter is applied, and by 34 with none.

---

## Step 5 — Signature transfer between cohorts

![Step 5](../figures/05_signature_transfer.png)

**Figure 5.** (a) The lesional signature scored in the response cohort, one marker per patient, bar = mean.
(b) The melanocyte-free part against 20,000 random lists of the same size.

Genes passing FDR < 0.05 in step 3, at most 200 per direction, no duplicates. Everything is on one scale:
the paired difference divided by the gene's SD over the 8 samples.

| Part of the signature | Genes | NR − R | Lower in NR | Sign-flip p | Random-set p | Same test on raw log₂ |
|---|---:|---:|---:|---:|---:|---:|
| Whole | 162 | −0.40 | 4 of 4 | 0.125 | 1.0 × 10⁻⁴ | 5.0 × 10⁻⁵ |
| Melanocyte genes only | 12 | −1.17 | 4 of 4 | 0.125 | 5.0 × 10⁻⁵ | 5.0 × 10⁻⁵ |
| **Melanocyte-free** | 150 | −0.34 | 3 of 4 | 0.25 | 0.0033 | 0.0025 |

**The two p-values answer different questions.** The random-set p asks whether this gene list is more
extreme than arbitrary lists. The sign-flip p asks whether patients show it, cannot go below 0.125 with
four pairs, and is not significant here. Step 9 asks what lies behind the random-set result.

| Published gene set | NR − R | Lower in NR | Random-set p |
|---|---:|---:|---:|
| KEGG melanogenesis | −0.26 | 4 of 4 | 0.19 |
| SenMayo (senescence) | −0.25 | 3 of 4 | 0.23 |
| Hallmark WNT/β-catenin | −0.22 | 3 of 4 | 0.43 |
| Hallmark TNF-α via NF-κB | −0.17 | 2 of 4 | 0.71 |
| Hallmark interferon-γ response | −0.12 | 3 of 4 | 0.93 |
| Hallmark inflammatory response | −0.05 | 2 of 4 | 1.00 |

Random lists themselves average −0.20, because non-responding samples detect fewer genes. None
of these sets differs from random lists, the interferon-γ response included.

Largest changes among the 150 melanocyte-free genes (112 are lower on average in non-responding lesions):

| Gene | log₂ NR − R | log₂FC in lesions | FDR in lesions | Lower in NR | Detected, R | Detected, NR |
|---|---:|---:|---:|---:|---:|---:|
| INPP4B | −6.03 | −0.86 | 0.0011 | 4 of 4 | 4/4 | 0/4 |
| POU2F2 | −5.14 | −0.50 | 0.013 | 4 of 4 | 4/4 | 2/4 |
| C1QB | −4.77 | −0.97 | 0.012 | 3 of 4 | 4/4 | 1/4 |
| ST8SIA4 | −4.64 | −0.91 | 8.5 × 10⁻⁴ | 3 of 4 | 4/4 | 1/4 |
| CD226 | −3.97 | −1.20 | 0.0038 | 3 of 4 | 4/4 | 1/4 |
| TNFRSF1B | −3.58 | −0.72 | 0.0025 | 4 of 4 | 4/4 | 2/4 |
| RGS5 | −3.48 | −0.38 | 0.011 | 3 of 4 | 3/4 | 1/4 |
| WARS | −3.44 | −0.58 | 0.013 | 3 of 4 | 4/4 | 2/4 |
| KCNMA1 | −3.38 | −0.83 | 0.0062 | 3 of 4 | 4/4 | 2/4 |
| KCNAB2 | −3.33 | −1.08 | 0.016 | 2 of 4 | 2/4 | 0/4 |

Most of these are genes that several non-responding samples do not detect at all, so the size of the
change is not a measured ratio.

---

## Step 6 — Pathway annotation, response cohort

![Step 6](../figures/06_pathway_response.png)

**Figure 6.** (a) Gene sets at p < 0.01 for the 27 candidates against 2,000 random lists with the same
detection pattern. (b) The same count for each label arrangement. (c) Preranked GSEA, sets at FDR < 0.25.

- 0 of 12,387 sets reach BH < 0.05. 12 reach p < 0.01, which 78% of matched random lists equal or beat.
- The true labels rank 4th of 8 for over-representation and 3rd of 8 for GSEA.
- GSEA gives 15 sets at FDR < 0.25, led by BIOCARTA_INTEGRIN_PATHWAY (NES −1.84, FDR 0.022).

**No pathway can be named from this cohort.**

---

## Step 7 — Pathway annotation, lesional cohort

![Step 7](../figures/07_pathway_disease.png)

**Figure 7.** (a) Enriched gene sets for the step-3 gene list, against random lists of the same size under
the same correction. (b) Enrichment scores of the 975 sets scored in both cohorts. (c) Strongest sets in
preranked GSEA.

| Gene list | Genes | Sets at BH < 0.05 | Random median | Random 95th pct | p |
|---|---:|---:|---:|---:|---:|
| down in lesional [whole] | 39 | 53 | 0 | 0 | 2.0 × 10⁻⁴ |
| down in lesional [melanocyte-only] | 13 | 20 | 0 | 0 | 2.0 × 10⁻⁴ |
| down in lesional [melanocyte-free] | 26 | 27 | 0 | 0 | 4.0 × 10⁻⁴ |
| up in lesional [whole] | 8 | 0 | 0 | 0 | 1 |
| up in lesional [melanocyte-free] | 8 | 0 | 0 | 0 | 1 |
| both directions [whole] | 47 | 20 | 0 | 0 | 6.0 × 10⁻⁴ |
| both directions [melanocyte-only] | 13 | 20 | 0 | 0 | 2.0 × 10⁻⁴ |
| both directions [melanocyte-free] | 34 | 6 | 0 | 0 | 4.0 × 10⁻⁴ |

5,000 random lists each. BH runs over all 11,174 testable sets for the real and the random lists alike.
Nothing is enriched among the up-regulated genes.

Melanocyte-free, down in lesions, top 8 of 27:

| Gene set | Overlap | Fold | BH | Genes |
|---|---:|---:|---:|---|
| GOCC_T_CELL_RECEPTOR_COMPLEX | 3/6 | 244 | 0.0017 | CD247, CD3G, SKAP1 |
| GOBP_ADAPTIVE_IMMUNE_RESPONSE | 7/242 | 14 | 0.0023 | CD226, CD247, CD3G, CLEC10A, IL4I1, LEF1, SKAP1 |
| GOMF_ORGANIC_ACID_BINDING | 5/107 | 23 | 0.0066 | COL11A1, HBA1, HBA2, PTGDS, RYR2 |
| REACTOME_IMMUNOREGULATORY_INTERACTIONS_BETWEEN_A_LYMPHOID_AND_A_NON_LYMPHOID_CELL | 4/51 | 38 | 0.0066 | CD226, CD247, CD3G, CD96 |
| GOBP_GAMMA_DELTA_T_CELL_ACTIVATION | 3/15 | 98 | 0.0066 | CD247, CD3G, LEF1 |
| GOBP_MONOATOMIC_ION_TRANSMEMBRANE_TRANSPORT | 8/483 | 8 | 0.0066 | CCL21, FXYD6, KCNAB2, MMP9, NDUFS7, RYR2, SLC15A3, SLC26A7 |
| WP_NETWORK_MAP_OF_SARS_COV_2_SIGNALING_PATHWAY | 5/128 | 19 | 0.0085 | CCL21, CD226, CD247, CD3G, SKAP1 |
| GOBP_MONOATOMIC_CATION_TRANSMEMBRANE_TRANSPORT | 7/405 | 8 | 0.017 | CCL21, FXYD6, KCNAB2, MMP9, NDUFS7, RYR2, SLC15A3 |

**GSEA** scored 2,899 sets (GO left out for memory); 122 reach FDR < 0.05. By the name patterns in the script:

- **45 immune sets, all lower in lesions**: HALLMARK_INTERFERON_GAMMA_RESPONSE −2.60, WP_EXTRAFOLLICULAR_AND_FOLLICULAR_B_CELL_ACTIVATION_BY_SARS_COV_2 −2.51, HALLMARK_INTERFERON_ALPHA_RESPONSE −2.31, WP_ALLOGRAFT_REJECTION −2.29.
- **20 proliferation sets, all higher**: HALLMARK_MYC_TARGETS_V1 +2.35, HALLMARK_E2F_TARGETS +2.19, HALLMARK_G2M_CHECKPOINT +2.13, WP_RETINOBLASTOMA_GENE_IN_CANCER +2.10.

**The cohorts do not converge.** Across 975 shared sets the scores correlate at r = +0.19, and 1 set
passes FDR < 0.25 in both (KEGG_SYSTEMIC_LUPUS_ERYTHEMATOSUS).

| Set | Lesional cohort | Response cohort |
|---|---|---|
| REACTOME_KERATINIZATION | +0.92, FDR 0.85 | +1.85, FDR 0.11 |
| BIOCARTA_INTEGRIN_PATHWAY | −1.34, FDR 0.44 | −1.84, FDR 0.02 |
| REACTOME_COLLAGEN_CHAIN_TRIMERIZATION | +1.43, FDR 0.31 | +1.96, FDR 0.12 |

---

## Step 8 — Marker panels per patient

![Step 8](../figures/08_marker_panels.png)

**Figure 8.** Change in each panel's score between a patient's lesion and their own non-lesional skin.
One marker per patient, n = 24, bar = mean, coloured where FDR < 0.05.

| Panel | Genes | Mean change | Patients down | Patients up | p (paired t) | FDR |
|---|---:|---:|---:|---:|---:|---:|
| Melanocyte | 11 | −1.29 | 23 | 1 | 3.0 × 10⁻⁹ | 3.6 × 10⁻⁸ |
| **Immune / interferon** | 20 | −0.67 | 22 | 2 | 2.4 × 10⁻⁵ | 1.4 × 10⁻⁴ |
| Phosphodiesterase | 7 | −0.43 | 15 | 9 | 0.0016 | 0.0064 |
| Proliferation | 12 | +0.54 | 7 | 17 | 0.0051 | 0.015 |
| Haemoglobin | 8 | −0.44 | 16 | 8 | 0.0095 | 0.021 |
| Adhesion / basement membrane | 12 | +0.22 | 6 | 18 | 0.011 | 0.021 |
| Notch | 10 | +0.19 | 7 | 17 | 0.047 | 0.08 |
| Keratinocyte differentiation | 10 | +0.15 | 11 | 13 | 0.24 | 0.36 |
| Hair-follicle structure | 18 | −0.09 | 11 | 13 | 0.28 | 0.37 |
| Bulge stem cell | 10 | −0.07 | 12 | 12 | 0.58 | 0.69 |
| Senescence | 7 | −0.06 | 12 | 12 | 0.63 | 0.69 |
| WNT | 10 | 0.00 | 11 | 13 | 1.00 | 1.00 |

The melanocyte result is circular, because missing melanocytes define a lesion. The immune result is not.
Immune signal is also lower than in the skin next to the lesion (−0.72, 22 of 23 patients, p = 2.8 × 10⁻⁴),
while that perilesional skin does not differ from non-lesional skin (−0.02, p = 0.93). Against healthy controls
lesions are lower by −0.35 (p = 0.018, FDR 0.043).

---

## Step 9 — Confound checks

![Step 9](../figures/09_confound_checks.png)

**Figure 9.** (a) Per-patient immune change against three confounds in the lesional cohort, n = 24; diamond =
immune change expected when the confound does not change. (b) The melanocyte-free signature against random
lists matched on detection and expression. (c) The same, patient by patient.

### Lesional cohort: the immune drop holds

| Confound | r | R² | p | Immune change at zero | p |
|---|---:|---:|---:|---:|---:|
| Melanocyte loss | 0.09 | 0.01 | 0.69 | −0.57 | 0.056 |
| Blood content (haemoglobin) | 0.42 | 0.18 | 0.042 | −0.52 | 9.9 × 10⁻⁴ |
| Follicle content (bulge genes) | −0.17 | 0.03 | 0.43 | −0.68 | 2.6 × 10⁻⁵ |

Blood content explains part of the drop and leaves most of it. Almost every lesion lost melanocytes, so the
melanocyte row extrapolates and is the least certain.

### Response cohort: the signal rests on one patient

| Check | Genes | NR − R | Random mean | Lower in NR | Random-set p |
|---|---:|---:|---:|---:|---:|
| Step 5 as is | 150 | −0.34 | −0.20 | 3 of 4 | 0.0033 |
| Random lists matched on detection and expression | 150 | −0.34 | −0.20 | 3 of 4 | 0.0053 |
| Without all-or-nothing genes (matched) | 149 | −0.33 | −0.21 | 3 of 4 | 0.0087 |
| Only genes detected in all 8 samples | 47 | −0.16 | −0.01 | 3 of 4 | 0.10 |
| Without patient 1 (matched) | 150 | −0.28 | −0.24 | 2 of 3 | 0.23 |
| Without patient 2 (matched) | 150 | −0.42 | −0.25 | 2 of 3 | 0.0026 |
| Without patient 3 (matched) | 150 | −0.46 | −0.29 | 3 of 3 | 0.0057 |
| Without patient 4 (matched) | 150 | −0.20 | −0.04 | 2 of 3 | 0.0031 |

| Patient | Signature | Matched random lists (95% range) | Excess | Share of excess | Genes detected, R → NR |
|---|---:|---:|---:|---:|---:|
| 1 | −0.52 | −0.11 (−0.35 to +0.13) | −0.41 | 76% | 0.60 → 0.55 |
| 2 | −0.08 | −0.07 (−0.24 to +0.11) | −0.02 | 3% | 0.75 → 0.70 |
| 3 | +0.01 | +0.07 (−0.12 to +0.25) | −0.06 | 10% | 0.67 → 0.72 |
| 4 | −0.76 | −0.71 (−0.92 to −0.49) | −0.06 | 10% | 0.75 → 0.43 |

**Patient 1 supplies 76% of the excess.** The other three lie inside the range of matched random
lists, and without patient 1 the result is gone (p = 0.23). Patient 4's large drop is matched by
random lists, because that non-responding library detects far fewer genes. Restricted to genes seen in
every sample, the signature is not significant (p = 0.10).
