# Melanocyte Regeneration in Vitiligo

### Why does repigmentation remain incomplete even when autoimmune inflammation is being treated?

An integrated transcriptomic reanalysis of two public human cohorts, asking what separates a
vitiligo lesion that repigments from one that does not.

**Status:** all scripts, input data, result tables and figures are here. `bash run_all.sh` rebuilds every
table and figure from the committed data. Findings were revised after an outside review; see
[`docs/CHANGES.md`](docs/CHANGES.md).

---

## 1. The question

Narrowband UVB (NB-UVB) is the standard therapy for non-segmental vitiligo. Within a single
patient, treated for the same duration with the same protocol, one lesion will repigment while
another stays white. Because the patient is their own control, genetics, drug exposure, adherence
and systemic immunity are all held constant — whatever separates a responding from a
non-responding lesion is **local to the skin**.

The field's dominant model is that persistent depigmentation reflects continuing IFN-γ-driven
attack through the CXCL9–CXCL10–CXCR3 axis. In the lesional cohort analysed here, established lesions show
less immune signal than the same patient's uninvolved skin. Whether that has anything to do with a lesion
failing to repigment is the open question, and four treated patients are too few to answer it.

---

## 2. Datasets

| Role | Accession | Samples | Assay | Contains outcome? |
|---|---|---:|---|---|
| **Response cohort** (2024) | [GSE256271](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE256271) | 8 (4 paired patients) | TempO-Seq, FFPE epidermal scrape | **Yes** — responding vs non-responding lesion |
| **Lesional cohort** (2026) | [GSE311770](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE311770) | 105 (28 patients, 27 controls) | Bulk RNA-seq, 1 mm full-thickness punch | No — lesional / perilesional / non-lesional / control |

The two are **complementary, not interchangeable**. Only the response cohort records treatment
outcome; only the lesional cohort has the power to characterise a lesion reliably. They differ in
tissue compartment (epidermal scrape vs full thickness) and chemistry, so a finding shared between
them is **convergence of direction, not replication**.

Both processed matrices are committed under [`data/`](data/) — see [`data/README.md`](data/README.md)
for provenance and licensing.

---

## 3. Analysis method

### Step 1 — Candidate gene audit of the response cohort
`scripts/01_candidate_gene_audit.py`

The 2024 paper reported 27 significant genes and singled out PDE4B, framing the result around WNT
signalling. On a platform where 40–66% of entries are zero, a gene can reach significance simply
by being detected in one group and missed in the other, so the audit asks whether the candidate
list is an expression difference or a detection gradient.

- Raw integer counts are **recovered** from the deposited DESeq2-normalised table (every value in a
  column is a whole multiple of 1/sizeFactor, so the counts invert exactly).
- Each gene is classified by detection pattern: how many of the 4 responding and 4 non-responding
  samples detect it at all. A gene seen in 4 and 0 is **all-or-nothing**.
- An **exact label-swap null** re-runs the same count over all 8 distinct within-pair label
  arrangements. If the real labels are special, they should yield more all-or-nothing genes than
  relabelled data.
- WNT membership is tested against every curated WNT/β-catenin set with a 20,000-draw random-list null.
  The background is every gene detected in at least one sample.

### Step 2 — Sample sheet for the lesional cohort
`scripts/02_build_sample_sheet.py`

Region, patient and plate are decoded from the sample names. The script **asserts** the resulting
design (24 lesional / 27 perilesional / 27 non-lesional / 27 control across 28 patients) and fails
loudly if it ever breaks. Well positions recover a two-plate layout that is absent from the GEO
metadata; all 105 samples fit it, and plate is mildly unbalanced against group (χ², p = 0.28).

### Step 3 — Differential expression
`scripts/03_differential_expression.R`

edgeR with TMM normalisation, Benjamini–Hochberg correction, and thresholds of FDR < 0.05 and
|log₂FC| ≥ 1, matching the source publication. Genes are filtered with `filterByExpr(group = tissue)` in
every model, as in step 4. Each table is written by Ensembl ID and by gene symbol. Three models:

| Model | Design | Applies to |
|---|---|---|
| Paired | `~ patient + tissue` | the three within-patient contrasts |
| Unpaired | `~ 0 + tissue` | all six contrasts |
| Plate-adjusted | `~ 0 + tissue + plate` | sensitivity check |

Controls contributed one biopsy each and have no patient to block on, so the paired design cannot
apply to the three comparisons against healthy controls.

### Step 4 — Filter sensitivity
`scripts/04_filter_sensitivity.R`

The source paper documents its thresholds but not its gene filtering or test function. This script
varies filter × dispersion treatment × test function on the published design and reports the DEG
count for each combination. **Filtering dominates**: the count for lesional vs non-lesional ranges from 51
to 197, and none of the combinations gives the published 40.

### Step 5 — Cross-cohort signature transfer
`scripts/05_signature_transfer.py`

The cohorts cannot be merged. What travels between them is a **signature** — a gene list with a
direction, scored per sample as a mean z-score. Only genes passing FDR < 0.05 in step 3 enter it, at most
200 per direction, without duplicates.

The obstacle is circularity: a vitiligo signature is dominated by melanocyte genes, because the
defining feature of a lesion is that its melanocytes are gone. A non-responding lesion is by
definition still depigmented, so "the disease signature is stronger in non-responding lesions" is
guaranteed and says nothing about mechanism — **the outcome variable is the confounder**.

Every signature is therefore scored three ways:

- **whole** — the signature as it comes
- **melanocyte-only** — just its pigmentation genes
- **melanocyte-free** — every melanocyte gene removed

Only the third can describe something that melanocyte counting does not. Each is tested with an
exact sign-flip p over the 4 patient pairs **and** a 20,000-draw random gene-set null, both on the same
z-score scale. These answer different questions and neither stands in for the other.

### Steps 6 and 7 — Pathway annotation
`scripts/06_pathway_annotation_response.py` · `scripts/07_pathway_annotation_disease.py`

Over-representation and preranked GSEA against GO, Reactome, KEGG, WikiPathways, Hallmark, BioCarta and
PID.

- The background is the genes **actually tested**, and set sizes are recounted within it.
- Multiple-testing correction runs over **every** gene set, including those the list does not touch, for the
  real list and for random lists alike.
- A **competitive null** asks how many sets an arbitrary list of the same size calls significant.
- Step 7 splits enrichment by melanocyte membership, as in step 5. GO is left out of its GSEA for memory.

### Step 8 — Marker panels per patient
`scripts/08_marker_panels.py`

Twelve marker panels scored per sample, asking whether **each patient's own lesion** shows the shift. The
table gives patients up and patients down for every panel.

### Step 9 — Confound checks
`scripts/09_confound_checks.py`

Tries to explain steps 5 and 8 away. In the lesional cohort, the per-patient immune change is regressed on
melanocyte, blood and follicle content. In the response cohort, the signature is compared with random lists
matched on detection and expression, patient by patient, and with each patient left out.

---

## 4. Key results

Full tables and all nine figures: [`docs/RESULTS.md`](docs/RESULTS.md).
What changed after review: [`docs/CHANGES.md`](docs/CHANGES.md).

### The 2024 sequencing list cannot single out a gene

- **23 of 27** significant genes, and **all ten** top candidates, are detected in every sample of one group
  and none of the other. The true labels rank **3rd of 8** against shuffled labels.
- 2 of the ten (CSNK1G3, MAML1) carry a WNT annotation, which random lists match 8% of the time.
- No pathway is enriched; 78% of matched random lists do as well or better.

This concerns the sequencing only. The authors confirmed PDE4B separately by *in situ* hybridisation and
WNT10B by immunostaining, and nothing here tests those results.

### A lesion has less immune signal than the patient's own uninvolved skin

![Marker panels per patient](figures/08_marker_panels.png)

Lesional vs own non-lesional skin, 24 patients:

| Panel | Mean change | Patients | FDR |
|---|---:|---:|---:|
| Melanocyte | −1.29 | 23 down, 1 up | 3.6 × 10⁻⁸ |
| **Immune / interferon** | −0.67 | 22 down, 2 up | 1.4 × 10⁻⁴ |
| Phosphodiesterase | −0.43 | 15 down, 9 up | 0.0064 |
| Proliferation | +0.54 | 7 down, 17 up | 0.015 |
| Adhesion / basement membrane | +0.22 | 6 down, 18 up | 0.021 |
| Notch | +0.19 | 7 down, 17 up | 0.08 |
| Bulge stem cell | −0.07 | 12 down, 12 up | 0.69 |
| Senescence | −0.06 | 12 down, 12 up | 0.69 |
| WNT | 0.00 | 11 down, 13 up | 1.00 |

GSEA agrees: **45 immune sets pass FDR < 0.05 and all are lower** in lesions (interferon-γ response, NES −2.60, is
the strongest), and 20 proliferation sets pass and all are higher. The melanocyte-free part of the gene
list is enriched for 27 sets, led by the T-cell receptor complex. Differing blood or follicle
content does not explain the immune drop away, and it is unrelated to how much melanocyte signal a lesion
lost (r = 0.09, step 9).

### Whether failed lesions share it: not established

![Confound checks](figures/09_confound_checks.png)

The melanocyte-free lesional signature is lower in non-responding than in responding lesions, more so than
in random gene lists (p = 0.0033; 0.0053 against detection-matched lists). **That rests on one patient.**

- Patient 1 supplies 76% of the excess. Without that patient, p = 0.23.
- Across patients the exact test gives p = 0.25 (3 of 4 lower; the floor with four pairs is 0.125).
- Restricted to genes detected in every sample, p = 0.10.

So the link from "lesions are immunologically quiet" to "the quietest lesions fail to repigment" is a
hypothesis, not a finding.

### Interpretation: two readings the data cannot separate

1. **Burnt-out lesion.** The melanocytes are gone, so the antigen is gone, so the infiltrate has
   resolved. *The duller explanation, and the more likely one.*
2. **Permissive microenvironment.** Repigmentation needs some inflammatory signalling to recruit and
   activate melanocyte precursors, and a lesion that has gone cold has lost it.

Telling them apart needs **lesion duration** and disease activity, which neither cohort records, and
**biopsies taken before treatment** with the outcome followed per lesion. The response cohort was sampled
after treatment only.

**No consistent per-patient change was found** for WNT, senescence, bulge stem-cell or hair-follicle genes.
That is a lack of evidence in bulk tissue, not proof that they play no part.

Constraints: [`docs/LIMITATIONS.md`](docs/LIMITATIONS.md)

---

## 5. Reproducing the analysis

```bash
pip install -r requirements.txt
Rscript -e 'BiocManager::install(c("edgeR", "limma", "statmod"))'   # R 4.4 or later

bash run_all.sh            # every step and figure, from cleared results; about 30 minutes
bash run_all.sh --plots    # figures only, from the existing results
```

`run_all.sh` lists the exact command for each step, so any one can be run alone, and it stops at the first
failure. Every Python script takes `--help`. Step 4 takes most of the time; step 7 needs about 2 GB of memory.
Random draws use fixed seeds, so repeated runs give the same tables.

To trace a figure or a number: figure `0X` is drawn by `scripts/plots/plot_0X_*.py` from `results/0X_*/`,
which is written by `scripts/0X_*`.

---

## 6. Repository layout

```text
.
├── README.md
├── run_all.sh                               # runs everything, in order
├── requirements.txt
├── data/
│   ├── README.md                            # provenance and licensing
│   ├── GSE256271_normalized_expression.csv.gz
│   ├── GSE311770_rsem_gene_counts.tsv.gz
│   ├── GSE311770_sample_sheet.csv           # built by script 02
│   ├── GSE311770_geo_sample_metadata.csv
│   ├── annotation/ensembl_to_symbol.csv.gz
│   └── genesets/*.gmt.gz                    # MSigDB v2023.2.Hs
├── scripts/
│   ├── common.py                            # shared functions and gene lists
│   ├── 01_candidate_gene_audit.py
│   ├── 02_build_sample_sheet.py
│   ├── 03_differential_expression.R
│   ├── 04_filter_sensitivity.R
│   ├── 05_signature_transfer.py
│   ├── 06_pathway_annotation_response.py
│   ├── 07_pathway_annotation_disease.py
│   ├── 08_marker_panels.py
│   ├── 09_confound_checks.py
│   └── plots/plot_01_*.py … plot_09_*.py    # one figure per step
├── results/                                 # one folder per step, 01 and 03 to 09
├── figures/                                 # one figure per step, 01 to 09
└── docs/
    ├── RESULTS.md                           # every table and figure
    ├── CHANGES.md                           # what changed after review, and why
    └── LIMITATIONS.md
```

`scripts/common.py` holds the shared machinery: GEO table reading, raw-count recovery,
Benjamini–Hochberg, exact sign-flip and label-swap nulls, the random gene-set null, GMT loading and
signature scoring.

---

## 7. Relationship to the source publications

This repository documents an **independent reanalysis** of public data. It is not affiliated with
the original authors, and all data remain attributed to their submitters.

Two points of difference are worth stating plainly for anyone comparing numbers:

- **The lesional-cohort DEG counts do not match the publication exactly.** Under the paper's stated
  design with edgeR's default filter, the deposited RSEM matrix gives 51 genes for lesional vs
  non-lesional where the paper reports 40. The filter sensitivity grid (step 4) shows no
  combination of documented choices reaching 40. The most likely remaining source is the count
  matrix itself: the paper describes feature counts while GEO deposits RSEM gene counts, which
  apportions multi-mapping reads probabilistically and returns non-integer estimates. The matrix
  analysed in the paper is not deposited, so this is described as a **reanalysis, not a
  reproduction**.
- **Statistics run on Ensembl IDs**; gene symbols are attached for display only, from
  `data/annotation/ensembl_to_symbol.csv.gz`. The source paper used Ensembl release 112; this table
  derives from a GEO annotation column and should be replaced with release 112 for exact label
  agreement. Mapping affects labels, not p-values.

---

## 8. References

1. Goldstein NB, et al. **Vitiligo non-responding lesions to narrow band UVB have intriguing
   cellular and molecular abnormalities that may prevent epidermal repigmentation.** *Pigment Cell
   & Melanoma Research* 2024;37(3):378–390. <https://doi.org/10.1111/pcmr.13160>
2. Berrevoet D, Belpaire A, Van Caelenberg E, Boone B, Cattebeke G, Gansemans Y, Callens E,
   Deserranno K, Deforce D, Speeckaert R, Van Nieuwerburgh F. **Minimally invasive 1 mm skin
   biopsies capture site-specific transcriptomic heterogeneity in vitiligo.** *Frontiers in
   Immunology* 2026;17:1829996. <https://doi.org/10.3389/fimmu.2026.1829996>
3. Shiu J, et al. **Multimodal analyses of vitiligo skin identify tissue characteristics of stable
   disease.** *JCI Insight* 2022;7(13):e154585. <https://doi.org/10.1172/jci.insight.154585>
4. Frisoli ML, Essien K, Harris JE. **Vitiligo: Mechanisms of Pathogenesis and Treatment.**
   *Annual Review of Immunology* 2020;38:621–648.
   <https://doi.org/10.1146/annurev-immunol-100919-023531>
5. Liu L, et al. **The IFN-γ–CXCL9/CXCL10–CXCR3 axis in vitiligo: Pathological mechanism and
   treatment.** *European Journal of Immunology* 2024;54(4):2250281.
   <https://doi.org/10.1002/eji.202250281>
6. Smyth GK. **Linear models and empirical Bayes methods for assessing differential expression in
   microarray experiments.** *Statistical Applications in Genetics and Molecular Biology*
   2004;3(1):Article 3.
