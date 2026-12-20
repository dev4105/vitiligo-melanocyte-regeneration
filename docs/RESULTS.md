# Results

Detailed findings per step. Numbers here are the ones in the committed result tables under
`results/`; the top-level README carries the summary.

---

## Step 1 — Candidate gene audit (GSE256271)

`results/01_candidate_audit/`

### The candidate list is a detection artefact

23 of the 27 FDR-significant genes, and all 10 of the paper's Figure 3a candidates, show an
all-or-nothing detection pattern — present in all four samples of one group, absent from all four
of the other.

The exact label-swap null (`allornothing_null.csv`) counts such genes under all 8 distinct
within-pair label arrangements:

| Configuration | Exclusive to responding | Exclusive to non-responding | Total |
|---|---:|---:|---:|
| **OBSERVED** | 4 | 22 | **26** |
| swap P3 | 2 | 36 | 38 |
| swap P2,3 | 4 | 22 | 26 |
| swap P2,4 | 19 | 6 | 25 |
| swap P4 | 21 | 1 | 22 |
| swap P2,3,4 | 14 | 2 | 16 |
| swap P3,4 | 11 | 3 | 14 |
| swap P2 | 0 | 14 | 14 |

Chance alone predicts about 31. The true labels rank **3rd of 8** — two arrangements produce more
all-or-nothing genes than the real one.

The eight configurations pick out **completely disjoint** gene sets, by mathematical necessity: each
gene's fixed detection pattern assigns it to exactly one configuration. The 181 genes detected in
exactly one sample per pair partition into the eight bins as 26, 22, 38, 14, 14, 25, 26, 16. Against
a uniform expectation χ² = 20.2 (p = 0.005); against a per-sample dropout-rate model χ² = 12.8
(p = 0.078). Per-sample detection rates range from 0.339 to 0.596.

### WNT is not supported

`wnt_membership.csv` — 1 of the 10 candidates (MAML1) belongs to any curated WNT set
(HALLMARK_WNT_BETA_CATENIN_SIGNALING). Across the full curated collection, 353 of the 15,623
detected genes (2.3%) are WNT members, so a random 10-gene set drawn from the same detection-matched
background matches that well **20% of the time**. There is no evidence of WNT involvement.

### Pathway annotation returns nothing

`results/06_pathway_response/` — 0 gene sets reach BH < 0.05 out of 12,387 tested; 12 reach nominal
p < 0.01, and the top hits are biologically incoherent (cardiac conduction, hindgut development,
response to fungicide). The detection-matched null gives empirical p = 0.777: **the real gene list
produces fewer pathway hits than random lists of the same size.** Label-swap calibration ranks the
true labels 4th of 8.

Preranked GSEA finds 15 sets at FDR < 0.25, led by BIOCARTA_INTEGRIN_PATHWAY (NES −1.84,
FDR 0.022), REACTOME_KERATINIZATION and CORNIFIED_ENVELOPE (both +1.85, FDR 0.105) and
COLLAGEN_CHAIN_TRIMERIZATION (+1.96, FDR 0.115). Label-swap calibration on Hallmark and KEGG ranks
the true labels 3rd of 8.

**Conclusion.** This cohort cannot support singling out PDE4B or naming WNT. It remains the only
paired record of treatment outcome, which is why it is retained as the target for step 5.

---

## Step 3 — Differential expression (GSE311770)

`results/03_differential_expression/`

DEG counts at FDR < 0.05 and |log₂FC| ≥ 1 (`summary.csv`):

| Contrast | Unpaired | Paired | Plate-adjusted | Published |
|---|---:|---:|---:|---:|
| Lesional vs control | 445 | — | 339 | 320 |
| Perilesional vs control | 133 | — | 134 | 92 |
| Non-lesional vs control | 201 | — | 126 | 124 |
| Lesional vs non-lesional | 65 | 51 | 75 | 40 |
| Lesional vs perilesional | 18 | 64 | 26 | 15 |
| Perilesional vs non-lesional | 2 | 0 | 2 | 0 |

The paired figure of 51 uses `filterByExpr(group=)`, which keeps 13,918 of 63,140 genes. Direction
splits agree well with the publication: for lesional vs control the published 45 up / 275 down
against 63 / 382 unpaired, a comparable ~1:6 ratio.

Plate is confounded with group (controls 9/18 across plates, lesional 13/11) but not significantly
(χ², p = 0.28). The plate-adjusted model is reported as a sensitivity check, and for the
within-patient contrasts the paired model already blocks on patient.

### Step 4 — Filter sensitivity

`results/04_filter_sensitivity/filter_sensitivity_grid.csv`

| Filter | Genes tested | glmQLFTest | glmLRT |
|---|---:|---:|---:|
| filterByExpr, default | 13,918 | 51 | 56 |
| filterByExpr, min.count = 5 | 16,043 | 82 / 83 | 90 |
| CPM > 1 in ≥ 12 | 18,131 | 136 / 135 | 145 |
| CPM > 0.5 in ≥ 6 | 23,210 | 178 | 197 |
| none | 38,810 | 155 / 121 | 149 |

(Paired values are robust = TRUE / FALSE.) Range 51–197. **No combination reaches 40.** The filter
dominates; the test function adds 5–19 genes and the dispersion treatment at most one.

### Marker panels, scored per patient

`results/07_pathway_disease/panel_per_patient_GSE311770.csv` — lesional vs own non-lesional, 24
patients with both tissues:

| Panel | Genes | Mean change | Patients down | t | p | BH |
|---|---:|---:|---:|---:|---:|---:|
| Melanocyte | 11 | −1.287 | 23/24 | −9.29 | 3.0e-09 | 3.3e-08 |
| **Immune / interferon** | 20 | **−0.667** | **22/24** | −5.28 | 2.4e-05 | 1.3e-04 |
| Phosphodiesterase | 7 | −0.427 | 15/24 | −3.58 | 0.0016 | 0.006 |
| Proliferation | 12 | +0.536 | 7/24 up | +3.10 | 0.0051 | 0.014 |
| Adhesion / BM | 12 | +0.218 | 6/24 up | +2.78 | 0.0106 | 0.023 |
| Notch | 10 | +0.193 | 7/24 up | +2.10 | 0.047 | 0.086 |
| KC differentiation | 10 | +0.146 | 11/24 | +1.20 | 0.243 | 0.382 |
| HF structure | 18 | −0.093 | 11/24 | −1.10 | 0.281 | 0.386 |
| Bulge stem cell | 10 | −0.068 | 12/24 | −0.56 | 0.582 | 0.691 |
| Senescence | 7 | −0.063 | 12/24 | −0.49 | 0.628 | 0.691 |
| WNT | 10 | 0.000 | 11/24 | 0.00 | 0.999 | 0.999 |

Panel-level and per-patient tests **disagree** for keratinocyte differentiation, hair-follicle
structure, bulge stem cell and adhesion. A panel mean can be carried by one or two extreme genes;
requiring most patients to show the shift individually cannot. The follicular panels are the
clearest case — the panel mean looked significant, driven by LHX2 (−1.66) while LGR6 went the other
way (+1.33, FDR 7.7e-04), and only 12 of 24 patients move. **Follicular reservoir depletion is not
supported**, despite being the most mechanistically appealing hypothesis available.

### Gene level, paired model

Strongest down: DCT −5.80, SERPINA3 −3.93, PMEL −3.59, TRPM1 −3.59, TYRP1 −3.30, BCAN −3.20,
MLANA −2.92, TYR −2.82, **CXCL9 −2.79**, HBA2 −2.65, CXCL13 −2.39, SLC24A5 −2.32.

Strongest up: HRNR +4.28, LINGO2 +1.60, AGBL2 +1.45, DLK2 +1.39, **LGR6 +1.35**, SULT1E1 +1.31,
POSTN +1.22, AKR1B10 +1.13.

All 11 interferon/cytotoxic panel genes are negative. Haemoglobin genes down (HBM −2.94,
HBA2 −2.65, HBA1 −2.47) indicate differing vascular content between sampling sites — tested
directly in step 5.

Under the stricter default filter, CXCL9, CXCL11 and GZMB fall below the expression threshold and
are not tested; the immune panel still runs 11 of 11 significant at mean −0.89. The per-patient
panel test above uses the unfiltered CPM matrix and so includes them regardless.

---

## Step 5 — Cross-cohort signature transfer

`results/05_signature_transfer/`

### Melanocyte decomposition

Lesional signature scored in GSE256271, non-responding minus responding:

| Stratum | Genes | Diff | Patients NR lower | Sign-flip p | Random-set p |
|---|---:|---:|---:|---:|---:|
| whole | 162 | −0.40 | 4/4 | 0.125 | 0.0001 |
| melanocyte-only | 12 | −1.17 | 4/4 | 0.125 | 0.0001 |
| **melanocyte-free** | 150 | −0.34 | 3/4 | 0.250 | 0.0025 |

Stability across four independent definitions of the same signature:

| Gene universe | Genes | Sign-flip p | Random-set p |
|---|---:|---:|---:|
| log-CPM moderated t | 135 | 0.250 | 0.1230 |
| edgeR paired, 17,744-gene universe | 130 | 0.250 | 0.0024 |
| edgeR unpaired | 141 | 0.375 | 0.0076 |
| edgeR paired, 13,918-gene universe | 150 | 0.250 | 0.0025 |

The log-CPM moderated-t result was the only one that failed, so the earlier conclusion that only
melanocyte content travels between cohorts reflected the weaker statistical method rather than the
gene list.

**The two tests answer different questions.** The random-set p asks whether this gene list is more
extreme than arbitrary lists of its size; the sign-flip p asks whether individual patient pairs show
it. Only the first changed. With four pairs the sign-flip p cannot fall below 0.125 however real the
effect, so patient-level evidence here is weak by construction and should not be reported as
equivalent to the gene-list result.

### Confound tests

| Confound | Test | Result |
|---|---|---|
| Melanocyte loss | correlation of per-patient changes | r = +0.117 |
| Blood content | haemoglobin regressed out | slope +0.277, R² = 0.126, p = 0.089; intercept −0.640 |
| Follicle content | bulge score regressed out | R² = 0.028, r = −0.167, p = 0.435 |
| Dropout | restrict to the 4,618 genes detected in all 8 samples | 36 of 177 genes retained; diff −0.228, **4/4 patients**, sign-flip 0.125, random-set 0.0162 |
| Library complexity | detection rate, NR minus R | mean −0.072, 3/4 lower, sign-flip 0.375 — driven by one patient (−0.253); **not systematic** |

Immune change itself: mean −0.763 across 24 patients, 22/24 down, t = −6.24, p = 2.3e-06.

Of the 177 melanocyte-free genes, exactly **one** (INPP4B) is strictly all-or-nothing and is
discounted. The rest are graded (4/4 vs 1–2/4).

### Contributing genes

`results/05_signature_transfer/` and the step-3 tables. Strongest, with disease-contrast log₂FC:

| Gene | NR − R | Disease log₂FC | Disease FDR | Patients consistent |
|---|---:|---:|---:|---:|
| INPP4B *(artefact, discounted)* | −6.03 | −0.84 | 1.2e-03 | 4 |
| POU2F2 | −5.14 | −0.49 | 1.5e-02 | 4 |
| C1QB | −4.77 | −0.95 | 1.3e-02 | 3 |
| ST8SIA4 | −4.64 | −0.90 | 1.0e-03 | 3 |
| CD226 | −3.97 | −1.19 | 4.3e-03 | 3 |
| **CXCL9** | −3.74 | −2.79 | 1.2e-04 | 3 |
| TNFRSF1B | −3.58 | −0.71 | 2.9e-03 | 4 |
| WARS | −3.44 | −0.57 | 1.6e-02 | 3 |
| IL32 | −3.01 | −1.24 | 8.7e-04 | 3 |
| GBP4 | −2.79 | −0.78 | 1.0e-02 | 3 |

96 of 130 measured genes point the disease direction. Both columns negative: lower in a lesion than
in uninvolved skin, and lower again in lesions that failed to repigment.

### Pathway-level signatures in the response cohort

| Signature | Diff NR − R | Patients | Random-set p |
|---|---:|---:|---:|
| KEGG_MELANOGENESIS | −0.26 | 0/4 NR higher | 0.0221 |
| HALLMARK_WNT_BETA_CATENIN | −0.22 | 1/4 | 0.1231 |
| SAUL_SEN_MAYO (senescence) | −0.25 | 1/4 | 0.3821 |
| HALLMARK_INTERFERON_GAMMA_RESPONSE | −0.12 | 1/4 | 0.8369 |
| HALLMARK_TNFA_SIGNALING_VIA_NFKB | −0.17 | 2/4 | 0.9217 |
| HALLMARK_INFLAMMATORY_RESPONSE | −0.05 | 2/4 | 0.9535 |

Melanogenesis is maximally consistent (all 4 patients), which is expected from depigmented tissue.
The broad inflammatory Hallmark sets are null in this cohort — the signal is carried by the specific
T-cell/NK/chemokine genes identified in step 7, not by generic inflammation sets.

---

## Step 7 — Pathway annotation (GSE311770)

`results/07_pathway_disease/`

### Competitive random-set null

`ORA_random_null.csv` — 2,000 draws per stratum:

| Stratum | Genes | Sets at BH < 0.05 | Random median | Random 95th | Empirical p |
|---|---:|---:|---:|---:|---:|
| down in lesional [whole] | 107 | 190 | 0 | 0 | 0.0000 |
| down in lesional [melanocyte-only] | 20 | 69 | 0 | 0 | 0.0000 |
| down in lesional [melanocyte-free] | 87 | 186 | 0 | 0 | 0.0000 |
| up in lesional [whole] | 20 | 9 | 0 | 0 | 0.0000 |
| up in lesional [melanocyte-free] | 20 | 9 | 0 | 0 | 0.0005 |
| both directions [whole] | 127 | 159 | 0 | 0 | 0.0000 |
| both directions [melanocyte-only] | 20 | 69 | 0 | 0 | 0.0000 |
| both directions [melanocyte-free] | 107 | 116 | 0 | 0 | 0.0000 |

Arbitrary gene lists of the same size give a median of **zero** significant sets. This is the
opposite of the GSE256271 result, where the real list underperformed random lists; the difference
is sample size and dropout, not biology.

### Melanocyte-free over-representation

| Gene set | Overlap | Fold | BH | Genes |
|---|---:|---:|---:|---|
| HALLMARK_ALLOGRAFT_REJECTION | 9/150 | 8.8 | 2.0e-03 | CD247, CD28, CD3G, CD96, CXCL13, CXCL9, GZMB, KLRD1, MMP9 |
| GOCC_HEMOGLOBIN_COMPLEX | 3/5 | 87.5 | 2.0e-03 | HBA1, HBA2, HBM |
| BIOCARTA_TCAPOPTOSIS | 3/5 | 87.5 | 2.0e-03 | CD247, CD28, CD3G |
| WP_NK_CELL_INTERACTIONS | 4/16 | 36.5 | 2.0e-03 | CD226, CD96, GZMB, TIGIT |
| GOMF_OXYGEN_CARRIER_ACTIVITY | 3/6 | 73.0 | 2.8e-03 | HBA1, HBA2, HBM |
| GOMF_CXCR_CHEMOKINE_RECEPTOR_BINDING | 3/7 | 62.5 | 3.1e-03 | CXCL9, CXCL11, CXCL13 |
| GOBP_GRANULOCYTE_CHEMOTAXIS | 6/78 | 11.2 | 3.5e-03 | CSF3R, CXCL11, CXCL13, CXCL9, MDK, S100A7 |
| GOBP_ADAPTIVE_IMMUNE_RESPONSE | 11/335 | 4.8 | 3.8e-03 | — |
| GOBP_T_CELL_ACTIVATION | 12/423 | 4.1 | 5.5e-03 | — |

Up in lesional (20 genes, 9 sets): Notch regulation (DLK2, DLX1, POSTN), primary alcohol catabolism
(AKR1B10, SULT1E1), glycosaminoglycan binding (HMMR, LGR6, POSTN).

The melanocyte-only stratum returns pigmentation at fold enrichments of 171–275 — circular by
design, and the reason the decomposition exists.

### GSEA

`GSEA.csv.gz` — 3,018 curated sets, 208 at FDR < 0.05.

Immune, all negative: HALLMARK_INTERFERON_GAMMA_RESPONSE −2.57, WP_ALLOGRAFT_REJECTION −2.41,
HALLMARK_INTERFERON_ALPHA_RESPONSE −2.35, KEGG_INTESTINAL_IMMUNE_NETWORK_FOR_IGA −2.28,
REACTOME_COMPLEMENT_CASCADE −2.28, KEGG_GRAFT_VERSUS_HOST_DISEASE −2.24,
KEGG_AUTOIMMUNE_THYROID_DISEASE −2.22, REACTOME_INTERFERON_ALPHA_BETA_SIGNALING −2.22,
KEGG_ALLOGRAFT_REJECTION −2.20, REACTOME_PD_1_SIGNALING −2.14, KEGG_ASTHMA −2.10.

Proliferation, all positive: HALLMARK_MYC_TARGETS_V1 +2.54, HALLMARK_E2F_TARGETS +2.35,
HALLMARK_G2M_CHECKPOINT +2.27, WP_RETINOBLASTOMA_GENE_IN_CANCER +2.27,
REACTOME_RRNA_PROCESSING +2.15.

21 immune sets pass FDR < 0.05 and every one is negative; 7 proliferation sets pass and every one
is positive.

### Cross-cohort convergence — a negative result

`convergence.csv`, `GSEA_both_datasets.csv`

| Gene set | GSE311770 | GSE256271 |
|---|---|---|
| REACTOME_KERATINIZATION | NES +0.91, FDR 0.825 | NES +1.85, FDR 0.105 |
| REACTOME_FORMATION_OF_THE_CORNIFIED_ENVELOPE | NES +0.91, FDR 0.825 | NES +1.85, FDR 0.105 |
| BIOCARTA_INTEGRIN_PATHWAY | NES −1.17, FDR 0.552 | NES −1.84, FDR 0.022 |
| REACTOME_COLLAGEN_CHAIN_TRIMERIZATION | NES +1.41, FDR 0.251 | NES +1.96, FDR 0.115 |

Across 974 sets scored in both cohorts, NES correlation is **r = +0.196**, and exactly **one** set
reaches FDR < 0.25 in both (KEGG_SYSTEMIC_LUPUS_ERYTHEMATOSUS, −2.07 and −1.65, same direction).

An earlier reading of this project held that keratinisation converged across the two cohorts. That
was based on comparing top-hit lists by eye and is **withdrawn**. HRNR genuinely is the strongest
upregulated gene in GSE311770 (+4.28, FDR 0.011) but it is an isolated gene, not a replicating
programme. Collagen trimerisation is the only axis worth revisiting, and it is marginal in both.
