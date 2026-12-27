# Melanocyte Regeneration in Vitiligo

### Why does repigmentation remain incomplete even when autoimmune inflammation is being treated?

An integrated transcriptomic reanalysis of two public human cohorts, asking what separates a
vitiligo lesion that repigments from one that does not.

**Status:** analysis complete. All scripts, input data, result tables and limitations are in this
repository and can be re-run end to end.

---

## 1. The question

Narrowband UVB (NB-UVB) is the standard therapy for non-segmental vitiligo. Within a single
patient, treated for the same duration with the same protocol, one lesion will repigment while
another stays white. Because the patient is their own control, genetics, drug exposure, adherence
and systemic immunity are all held constant — whatever separates a responding from a
non-responding lesion is **local to the skin**.

The field's dominant model is that persistent depigmentation reflects continuing IFN-γ-driven
attack through the CXCL9–CXCL10–CXCR3 axis. This reanalysis tests that model against the data,
and finds it pointing the other way.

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
- WNT membership is tested against curated sets with a 20,000-draw random-set null, using a
  **detection-matched background** so the comparison is to genes that could have been detected.

### Step 2 — Sample sheet for the lesional cohort
`scripts/02_build_sample_sheet.py`

Region, patient and plate are decoded from the sample names. The script **asserts** the resulting
design (24 lesional / 27 perilesional / 27 non-lesional / 27 control across 28 patients) and fails
loudly if it ever breaks. Well positions recover a two-plate layout that is absent from the GEO
metadata; all 105 samples fit it, and plate is mildly unbalanced against group (χ², p = 0.28).

### Step 3 — Differential expression
`scripts/03_differential_expression.R`

edgeR with TMM normalisation, Benjamini–Hochberg correction, and thresholds of FDR < 0.05 and
|log₂FC| ≥ 1, matching the source publication. Three models:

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
count for each combination. **Filtering dominates**: the gene count for lesional vs non-lesional
ranges from 51 to 197 across filters, while robust and non-robust quasi-likelihood dispersion
differ by at most one gene.

### Step 5 — Cross-cohort signature transfer
`scripts/05_signature_transfer.py`

The cohorts cannot be merged. What travels between them is a **signature** — a gene list with a
direction, scored per sample as a mean z-score.

The obstacle is circularity: a vitiligo signature is dominated by melanocyte genes, because the
defining feature of a lesion is that its melanocytes are gone. A non-responding lesion is by
definition still depigmented, so "the disease signature is stronger in non-responding lesions" is
guaranteed and says nothing about mechanism — **the outcome variable is the confounder**.

Every signature is therefore scored three ways:

- **whole** — the signature as it comes
- **melanocyte-only** — just its pigmentation genes
- **melanocyte-free** — every melanocyte gene removed

Only the third can describe something that melanocyte counting does not. Each is tested with an
exact sign-flip p over the 4 patient pairs **and** a 20,000-draw random gene-set null. These answer
different questions and are reported separately throughout.

### Steps 6 and 7 — Pathway annotation
`scripts/06_pathway_annotation_response.py` · `scripts/07_pathway_annotation_disease.py`

Over-representation and preranked GSEA against GO BP, Reactome, KEGG, WikiPathways, Hallmark,
BioCarta and PID. Three design choices matter:

- The background is the genes **actually tested**, never "all human genes", and gene set sizes are
  recounted *after* restriction to that background.
- Every test is paired with a **competitive random-set null**: how many pathway hits would an
  arbitrary gene list of the same size, drawn from the same background, produce? Any set of
  co-expressed genes from one tissue shares annotation, so without this null an enrichment table
  cannot be read as evidence that a signature picks out a process.
- Enrichment is split by melanocyte membership, as in step 5.
### Step 8 — Per-patient marker panels

`scripts/08_marker_panels.py`

Scores twelve marker panels as a mean z-score per sample and asks whether **each patient's own
lesion** shows the shift, rather than whether the pooled mean does. Several panels that look
significant on the pooled mean do not survive this. Reports `n_up`, `n_down`,
`n_consistent_with_mean` and an explicit `direction` for every panel, paired within patient and
unpaired against the healthy controls.

> This analysis previously existed only as an ad-hoc step outside the repository, and its table
> carried a single `n_down` column. Beside a positive mean change that reads as the opposite of the
> truth: `n_down = 7/24` on a panel that *rose* means 17 of 24 patients went **up**. That mislabel
> reached the summary tables and understated the proliferation result threefold. Scripting the step
> with explicit direction columns is the fix.



---

## 4. Key results

### The 2024 candidate list is a detection artefact

- **23 of 27** significant genes, and **all 10** of the paper's highlighted candidates, are
  all-or-nothing.
- The true labels produce 26 such genes; relabelled data produce 14–38, and chance predicts ~31.
  The true arrangement ranks **3rd of 8** — two arrangements produce more.
- **1 of 10** candidates (MAML1) sits in any curated WNT set. Across the full curated collection
  353 of 15,623 detected genes (2.3%) are WNT members, so a random 10-gene set matches that well
  **20% of the time** — no evidence of WNT involvement at all.
- Over-representation on this list returns nothing, and its detection-matched null shows the real
  list giving *fewer* hits than random lists (empirical p = 0.777).

PDE4B is the fifth entry in a list built from a detection gradient. This dataset cannot support
singling it out.

### A lesion is immunologically quieter than the patient's own uninvolved skin

Marker panels scored per patient in the lesional cohort, lesional vs own non-lesional (n = 24):

| Panel | Mean change | Patients | p (paired t) |
|---|---:|---:|---:|
| Melanocyte | −1.29 | 23/24 down | 3.0 × 10⁻⁹ |
| **Immune / interferon** | **−0.67** | **22/24 down** | **2.4 × 10⁻⁵** |
| Phosphodiesterase | −0.43 | 15/24 down | 0.0016 |
| Proliferation | +0.54 | 17/24 up | 0.0051 |
| Notch | +0.19 | 17/24 up | 0.047 |
| Bulge stem cell | −0.07 | 12/24 | 0.58 |
| Senescence | −0.06 | 12/24 | 0.63 |
| WNT | 0.00 | 11/24 | 0.999 |

GSEA makes the same point across 3,018 curated sets: **21 immune sets pass FDR < 0.05 and every one
is negative** — interferon-γ response (NES −2.57) is the single most extreme set in the analysis,
with allograft rejection, complement cascade, graft-versus-host disease and PD-1 signalling behind
it. **7 proliferation sets pass and every one is positive** (MYC targets +2.54, E2F targets +2.35).

The melanocyte result is circular — absent melanocytes are the inclusion criterion. The immune
result is not.

### Failed lesions are quieter still

The melanocyte-free lesional signature separates responding from non-responding lesions
(random-set p = 0.0025, 150 genes). It survives four attempts to explain it away:

| Confound | Test | Outcome |
|---|---|---|
| Melanocyte loss | correlation of per-patient changes | r = +0.09 — independent |
| Blood content | haemoglobin score regressed out | R² = 0.13, effect survives |
| Follicle content | bulge score regressed out | explains 3%, r = −0.17 |
| Dropout | restrict to genes detected in all 8 samples | holds; 4/4 patients |

**Patient-level evidence remains weak**: the exact sign-flip p is 0.250 (3 of 4 patients), and with
four pairs the smallest attainable value is 0.125. The random-set and sign-flip tests answer
different questions and neither substitutes for the other.

Over-representation identifies the melanocyte-free signature as a **T-cell programme** — T-cell
receptor complex, adaptive immune response, γδ T-cell activation, lymphocyte immunoregulatory
interactions — all reduced (27 sets at BH < 0.05). Random lists of the same size give a median of
**zero** significant sets.

> **Correction.** Earlier versions of this file reported several times as many enriched sets, and
> an enrichment for tissue regeneration among the up-regulated genes. Both came from two faults in
> our own code — BH applied asymmetrically between the real list and the random null, and an
> unsigned-integer underflow that gave every zero-overlap set a p-value of 0 instead of 1. The
> T-cell direction survives the fix; the counts are ~10× smaller and the regeneration enrichment is
> withdrawn. See the correction note in [docs/RESULTS.md](docs/RESULTS.md#step-7--pathway-annotation-gse311770).

### Interpretation: two readings the data cannot separate

1. **Burnt-out lesion.** The melanocytes are gone, so the antigen is gone, so the infiltrate has
   resolved. Non-responding lesions are simply the oldest. *The duller explanation, and the more
   likely one.*
2. **Permissive microenvironment.** Repigmentation requires inflammatory signalling to recruit and
   activate melanocyte precursors; a lesion that has gone cold has lost what it needs to recover.
   NB-UVB itself induces inflammation, which would fit.

The discriminating variable is **lesion duration**, with disease-activity scores alongside it.
Neither cohort records either. Reading 2 also predicts that *pre-treatment* immune tone should
predict response, and the response cohort was sampled only after treatment.

**Ruled out along the way:** senescence, WNT, adhesion/basement membrane, follicular reservoir
depletion, and dropout-as-signal.

Full findings: [`docs/RESULTS.md`](docs/RESULTS.md) · Constraints: [`docs/LIMITATIONS.md`](docs/LIMITATIONS.md)

---

## 5. Reproducing the analysis

### Requirements

```bash
pip install -r requirements.txt          # numpy, pandas, scipy, gseapy
```

R ≥ 4.4 with Bioconductor:

```r
BiocManager::install(c("edgeR", "limma", "statmod"))
```

### Run order

```bash
cd scripts

# Step 1 — candidate gene audit (response cohort)
python 01_candidate_gene_audit.py \
    --table ../data/GSE256271_normalized_expression.csv.gz \
    --gmt-dir ../data/genesets --out ../results/01_candidate_audit

# Step 2 — sample sheet (lesional cohort); asserts the published design
python 02_build_sample_sheet.py \
    --counts ../data/GSE311770_rsem_gene_counts.tsv.gz \
    --out ../data/GSE311770_sample_sheet.csv

# Step 3 — differential expression, three models.
# The 4th argument is the Ensembl->symbol map. Step 3 writes each table twice:
# by Ensembl ID, and as a symbol-keyed *_symbols.csv.gz copy that steps 5 and 7
# read. Omit it and those two steps have no input.
Rscript 03_differential_expression.R \
    ../data/GSE311770_rsem_gene_counts.tsv.gz \
    ../data/GSE311770_sample_sheet.csv \
    ../results/03_differential_expression \
    ../data/annotation/ensembl_to_symbol.csv.gz

# Step 4 — filter sensitivity grid
Rscript 04_filter_sensitivity.R \
    ../data/GSE311770_rsem_gene_counts.tsv.gz \
    ../data/GSE311770_sample_sheet.csv \
    ../results/04_filter_sensitivity

# Step 5 — cross-cohort signature transfer
python 05_signature_transfer.py \
    --target ../data/GSE256271_normalized_expression.csv.gz \
    --disease-de ../results/03_differential_expression/DE_lesional_vs_non_lesional_paired_symbols.csv.gz \
    --gmt-dir ../data/genesets --out ../results/05_signature_transfer

# Steps 6 and 7 — pathway annotation
python 06_pathway_annotation_response.py \
    --table ../data/GSE256271_normalized_expression.csv.gz \
    --gmt-dir ../data/genesets --out ../results/06_pathway_response

python 07_pathway_annotation_disease.py \
    --table ../results/03_differential_expression/DE_lesional_vs_non_lesional_paired_symbols.csv.gz \
    --gmt-dir ../data/genesets \
    --compare ../results/06_pathway_response/GSEA_ranked_list.csv \
    --n-draws 2000 --out ../results/07_pathway_disease

# Step 8 — per-patient marker panels, paired and vs control
python 08_marker_panels.py \
    --counts ../data/GSE311770_rsem_gene_counts.tsv.gz \
    --sample-sheet ../data/GSE311770_sample_sheet.csv \
    --annotation ../data/annotation/ensembl_to_symbol.csv.gz \
    --out ../results/08_marker_panels
```

Every script takes `--help`. Step 7 needs roughly 2 GB of memory and about 5 minutes; the others
are quicker. GO Biological Process is excluded from step 7's GSEA for memory reasons and is
included in its over-representation analysis.

---

## 6. Repository layout

```text
.
├── README.md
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
│   ├── common.py                            # shared toolbox
│   ├── 01_candidate_gene_audit.py
│   ├── 02_build_sample_sheet.py
│   ├── 03_differential_expression.R
│   ├── 04_filter_sensitivity.R
│   ├── 05_signature_transfer.py
│   ├── 06_pathway_annotation_response.py
│   ├── 07_pathway_annotation_disease.py
│   └── 08_marker_panels.py                  # per-patient panel scoring
├── results/
│   ├── 01_candidate_audit/
│   ├── 08_marker_panels/                    # panels_paired.csv, panels_vs_control.csv
│   ├── 03_differential_expression/          # 6 contrasts × 3 models
│   ├── 04_filter_sensitivity/
│   ├── 05_signature_transfer/
│   ├── 06_pathway_response/
│   └── 07_pathway_disease/
└── docs/
    ├── RESULTS.md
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
