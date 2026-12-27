# Limitations

What these data cannot support, consolidated. The per-step machine-generated versions are in
`results/06_pathway_response/LIMITATIONS.txt` and `results/07_pathway_disease/LIMITATIONS.txt`.

---

## Design and power

**Four patient pairs.** The response cohort (GSE256271) has four paired patients, so the exact
sign-flip test cannot return a value below 0.125 however real an effect is. No patient-level result
from that cohort can be strong. Findings there are exploratory and hypothesis-generating; they are
not a basis for a predictor.

**No treatment outcome in the powered cohort.** GSE311770 characterises a lesion well but records
no repigmentation response. The link between "what a lesion looks like" and "whether it recovers"
rests entirely on transferring a signature into the four-pair cohort.

**One patient carries that link.** Patient 1 supplies 76% of the melanocyte-free signature's excess over
detection-matched random lists. Without that patient the result is gone (p = 0.23), and it is not
significant in genes detected in every sample (p = 0.10). See step 9.

**Post-treatment sampling only.** The response cohort was sampled after NB-UVB. The permissive-
microenvironment hypothesis predicts that *pre-treatment* immune tone predicts response, which these
data cannot test.

**No lesion duration or disease-activity scores.** Neither cohort records either. These are the
variables that would distinguish a burnt-out lesion from a lesion that has lost a permissive
microenvironment, and their absence is why the interpretation stays open.

---

## Comparability between the two cohorts

The cohorts differ in **tissue compartment** (FFPE epidermal scrape vs 1 mm full-thickness punch),
**chemistry** (targeted TempO-Seq vs untargeted RNA-seq) and **power** (4 vs 28 patients).

An epidermal scrape largely **excludes dermal infiltrate**, so comparing immune content between the
two is comparing intraepidermal lymphocytes against whole-skin immune content. Agreement in
direction would be **convergence, not replication**. At pathway level even that is weak: enrichment scores
correlate at r = +0.19 and one set passes FDR < 0.25 in both.

Scrape depth and epidermal yield also vary between samples, which supplies a mundane alternative
reading of the response-cohort result. Samples detect between 43% and 75% of the genes seen in the cohort.
Patient 4's non-responding lesion detects 43% against 75% for the responding one, consistent with a thinner
scrape, which lowers almost every gene in that comparison.

---

## Measurement

**Bulk tissue cannot separate proportion from per-cell transcription.** A reduced immune signal is
consistent with fewer immune cells being present, which is the most likely reading, and says nothing
about the activation state of the cells that remain. Distinguishing these needs single-cell or
spatial data or a deconvolution step.

**Composition varies in more than melanocytes.** Haemoglobin genes move strongly in the lesional
contrast, indicating differing vascular or blood content between sampling sites. Haemoglobin change explains
18% of the per-patient immune change (p = 0.042). Most of the immune drop remains after adjustment (−0.52,
p = 0.001), but bulk data cannot eliminate this confound.

**Unnamed genes are invisible to pathway tests.** 1,210 tested genes have no symbol in the annotation table
used and are absent from every enrichment test. Four of them pass both thresholds.

**Weakly expressed genes are not tested.** The expression filter removes CXCL9, CXCL13, GZMB, TYR and HRNR
from the gene-level results. Panels in step 8 are scored on the unfiltered matrix and include them.

**Annotation bias.** GO, Reactome and KEGG describe well-studied genes far better than obscure ones,
so enrichment partly tracks research effort. Immune and pigmentation pathways are among the
best-annotated in the databases — which is a reason for caution about exactly the two signals this
analysis reports.

**Gene set resizing.** Set sizes are recounted after restriction to the tested background, so a
nominally large set can be a handful of genes here. This is the correct choice statistically but
means fold-enrichment values on small sets are unstable.

---

## Statistical scope

**Random-set and sign-flip tests are not interchangeable.** The random gene-set null asks whether a
gene list is more extreme than arbitrary lists of its size. The exact sign-flip test asks whether
individual patient pairs show the effect. A strong result on one says nothing about the other, and
both are reported separately throughout `docs/RESULTS.md`.

**GO is excluded from the step-7 GSEA** for memory reasons (10,461 sets). It is included in the
over-representation analysis.

**Gene-set choices are ours.** The marker panels, the melanocyte gene list and the name patterns that define
"immune" and "proliferation" sets were written by hand. They are in `scripts/common.py` and
`scripts/07_pathway_annotation_disease.py`.

**Enrichment is against expressed genes, not the genome.** The background is the genes actually
tested after filtering, so these results describe genes expressed in skin.

---

## Relationship to the source publications

**The lesional-cohort analysis is a reanalysis, not a reproduction.** Under the paper's stated design
with edgeR's default filter the deposited RSEM matrix gives 51 genes for lesional vs non-lesional
against the published 40, and the filter sensitivity grid shows no combination of documented choices
reaching 40. The paper does not state its gene filtering or test function, and describes feature
counts while GEO deposits RSEM estimates. The matrix analysed in the paper is not deposited.

**The control comparisons' model is unstated.** Controls contributed one biopsy each and have no
patient to block on, so the published `~patient_id + group` design cannot apply to the three
comparisons against healthy controls. The paper does not say what was used there.

**Age and sex cannot be adjusted.** GEO carries only `tissue: skin` per sample. The source paper
reports that patients and controls differ in both and does not adjust for either, so this confound
is present in the published analysis as well. Patient biopsies came from arm or leg while control
biopsies came from the upper arm — a limitation the original authors themselves flag.

**Plate was recovered, not supplied.** The two-plate layout was inferred from run index and well
position in the sample names; all 105 samples fit the scheme, which is why it is trusted, but it is
an inference and not metadata.

---

## Interpretation

A gene signature is evidence of an expression pattern, not of a causal mechanism or a clinical
outcome. The finding that a lesion is immunologically quiet has two readings that no analysis here
separates. That failed lesions are quieter still is not established.

1. the antigen is gone and the infiltrate has resolved, with non-responding lesions simply being the
   oldest; or
2. repigmentation requires inflammatory signalling that failed lesions have lost.

The first is the duller explanation and the more likely one. Deciding between them requires clinical
metadata that neither cohort carries.
