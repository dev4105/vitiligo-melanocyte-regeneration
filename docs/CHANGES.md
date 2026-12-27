# What changed after review

The first upload (commit `bfacc60`) was reviewed by hand. This file lists each comment, the fix, and what
it did to the results. "Before" always means that first upload.

---

## Conclusions that changed

| Claim | Before | Now |
|---|---|---|
| Failed lesions are immunologically quieter than responding ones | Presented as a key result that survived four checks | **Not established.** One of four patients supplies 76% of the signal; without that patient p = 0.23 |
| The signal holds in genes detected in every sample | 36 genes, 4 of 4 patients, p = 0.016 | **Does not hold.** 47 genes, 3 of 4 patients, p = 0.10 |
| Up-regulated genes are enriched for pathways (Notch regulation and others) | 9 sets | **Withdrawn.** 0 sets |
| No WNT involvement among the ten candidates | 1 of 10, random lists match 20% of the time, "no evidence at all" | 2 of 10 (CSNK1G3, MAML1), 8% of the time. Not significant, but weaker grounds for ruling it out |
| Adhesion / basement membrane genes ruled out | Listed as ruled out | **Wrong.** They rise in 18 of 24 patients (FDR 0.021) |

## Conclusions that held

- Lesions have less immune signal than the patient's own uninvolved skin: −0.67, 22 of 24 patients, FDR
  1.4 × 10⁻⁴. It survives adjustment for blood and follicle content.
- Proliferation genes rise in lesions, now correctly reported as 17 of 24 patients.
- The 2024 candidate list is all-or-nothing detection: 23 of 27 genes, true labels 3rd of 8.
- No pathway can be named from the response cohort, and the two cohorts do not converge.

---

## Comment by comment

### 1. Adhesion/BM 6/24 and Proliferation 7/24 "down" means they went up
Correct. The table had only a "patients down" column, and the documents quoted it as patients up.

| Panel | Before | Now |
|---|---|---|
| Proliferation | "7/24 up" | 17 up, 7 down |
| Adhesion / BM | "6/24 up" | 18 up, 6 down |
| Notch | "7/24 up" | 17 up, 7 down |

Script 08 now makes this table, which no script did before, with both counts. The mean changes did not move.

### 2. Different filters in scripts 03 and 04, mixed in the report
Correct. Script 03 used `filterByExpr(design = )`, which lets thousands of barely expressed genes through a
paired design. The uploaded gene tables were already on the strict filter while the summary and pathway
results were on the loose one. Everything now uses `group =`.

| Paired model | Genes tested, before | Now | DEGs, before | Now | Published |
|---|---:|---:|---:|---:|---:|
| Lesional vs non-lesional | 17,744 | 13,918 | 150 | 51 | 40 |
| Lesional vs perilesional | 18,025 | 14,180 | 64 | 18 | 15 |
| Perilesional vs non-lesional | 17,923 | 13,861 | 0 | 0 | 0 |

The plate-adjusted counts moved too: 339 → 301, 134 → 126, 126 → 110, 75 → 77 and 26 → 25. The unpaired
counts did not. CXCL9, CXCL13, GZMB, TYR and HRNR no longer pass the filter, so gene-level statements about
them were removed.

### 3. The pathway test gave the real list an unfair advantage (186 hits vs 0)
Correct. Gene sets with no matching gene were deleted before the multiple-testing correction for the real
list, but not for the random lists. To separate the two causes, the first upload's gene list was rebuilt and
tested with only the correction fixed:

| Gene list | Before | Correction fixed | Correction and filter fixed |
|---|---:|---:|---:|
| Down, all | 190 | 100 | 53 |
| Down, melanocyte genes | 69 | 38 | 20 |
| **Down, melanocyte-free** | **186** | **65** | **27** |
| Up, all | 9 | 0 | 0 |

Random lists still give a median of 0, so the down-regulated enrichment is real, and T-cell sets still lead it.

GSEA was not affected by this fault but was re-run on the stricter gene list: 208 → 122 sets at FDR < 0.05,
interferon-γ response −2.57 → −2.60. Counting themes by the same name patterns both times, immune sets went
from 56 lower and 1 higher to 45 lower and 0 higher, and proliferation sets from 28 to 20, all higher.

### 4. Remove duplicates from all lists
The symbol tables keep one row per gene, gene sets and panels are de-duplicated when loaded, and the
melanocyte list, which was written out twice, now exists once in `scripts/common.py`. Two rows with a repeated
label in GSE256271 are dropped from step 5. No signature gene was duplicated, so no number moved.

### 5. Script 05 took 200 genes without checking FDR, and mixed two scales
Correct on both. Genes must now pass FDR < 0.05. All 400 already did, so the signature is unchanged. The
random-set test now runs on the same z-score scale as the effect beside it, and the raw log₂ version sits in
its own file.

| | Before (raw log₂) | Now (z-score) |
|---|---:|---:|
| Melanocyte-free signature, random-set p | 0.0025 | 0.0033 |
| KEGG melanogenesis, random-set p | 0.022 | 0.19 |
| Melanocyte-free signature, difference | −0.34 | −0.34 |
| Melanocyte-free signature, sign-flip p | 0.25 | 0.25 |

### 6. No plots for every step
`scripts/plots/` holds one script per step and `figures/` one figure per step, 01 to 09.

### 7. Delete old results, re-run, compare
`run_all.sh` clears `results/` and `figures/` and runs every step. It was run from a fresh clone before upload.

### 8. Ensembl IDs not converted, and the pipeline crashes after step 4
Correct. Script 03 now adds symbols to every table and writes the `_symbols.csv.gz` files that steps 5 and 7
read.

---

## Found while fixing the above

- **The confound checks had no script.** Script 09 now runs them, and adds the two that changed the main
  conclusion: random lists matched on detection, and a patient-by-patient breakdown. Haemoglobin explains 18%
  of the immune change (p = 0.042), not 13% (p = 0.089); the earlier figure came from a calculation that was never scripted.
- **The WNT search missed most WNT gene sets.** The pattern could not match names joined by underscores and
  found 18 of 72.
- **All-or-nothing column headings were swapped.** 22 of the 26 genes are seen only in *responding* lesions and 4
  only in non-responding ones.
- **PDE4B and WNT10B.** The documents now say that the authors validated both outside the sequencing, which
  this analysis does not test.
- **Script 07 used a different random seed on every run**, and its limitations file wrongly said that the source
  paper did not use a paired model.
- **`gseapy` and `statsmodels`.** Without `gseapy`, steps 6 and 7 silently left GSEA out. They now stop. `statsmodels`
  was missing from `requirements.txt`.

### A correction to commit `18819dc`
That commit's message says pathway counts fell about tenfold and blames an integer overflow. Neither is right. The overflow
appeared only in an intermediate version and never affected an uploaded number, and the true change is the
table under comment 3. The same commit was made without `gseapy` and so lacked the GSEA results, which are back.
