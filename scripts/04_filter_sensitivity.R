# 04_filter_sensitivity.R
#
# Why this exists
# ---------------
# Berrevoet et al. (2026, Front Immunol 17:1829996) state their within-patient
# design explicitly:
#
#     design <- model.matrix(~patient_id + group)
#
# and report 40 DEGs for lesional vs non-lesional at BH < 0.05 and |log2FC| >= 1.
# Our paired analysis under the default filter gives 51. Same tool, same stated design, same
# thresholds, same normalization - so the gap lies in something the paper does
# NOT state. This script varies each undocumented choice one at a time and
# reports which, if any, lands on 40.
#
# What the paper does not state:
#   - gene filtering (no filterByExpr, no CPM cutoff described)
#   - the test function (glmQLFTest vs glmLRT vs exactTest)
#   - whether quasi-likelihood dispersion was robustified
#   - the provenance of the count matrix: the paper says "Feature counts were
#     TMM-normalized", which reads as featureCounts, while GEO deposits RSEM
#     gene counts. Those are different matrices and this script cannot bridge
#     them; it only bounds the other three.
#
# Output: filter_sensitivity_grid.csv, plotted by plots/plot_04_filter_sensitivity.py
# Run time: about 18 minutes on two cores.
#
# Usage
#   Rscript 04_filter_sensitivity.R <counts.tsv.gz> <sample_sheet.csv> <outdir>

suppressPackageStartupMessages({ library(edgeR) })

args <- commandArgs(trailingOnly = TRUE)
counts_path <- args[1]; sheet_path <- args[2]
outdir <- if (length(args) >= 3) args[3] else "results/04_filter_sensitivity"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

PUBLISHED <- 40          # lesional vs non-lesional, within-patient
FDR_CUT <- 0.05; LFC_CUT <- 1

cat("=== Load ===\n")
ct <- read.delim(gzfile(counts_path), row.names = 1, check.names = FALSE)
ss <- read.csv(sheet_path, stringsAsFactors = FALSE)
ss <- ss[match(colnames(ct), ss$sample), ]
stopifnot(!any(is.na(ss$sample)))
cat(sprintf("   %d genes x %d samples\n", nrow(ct), ncol(ct)))

# the within-patient contrast: only patients supplying BOTH regions
keep_s <- ss$tissue %in% c("lesional", "non_lesional")
sub <- ss[keep_s, ]
both <- names(which(table(sub$patient) == 2))
sub <- sub[sub$patient %in% both, ]
mat <- ct[, sub$sample, drop = FALSE]
cat(sprintf("   lesional vs non_lesional: %d patients with both tissues, %d samples\n",
            length(both), nrow(sub)))

grp <- factor(sub$tissue, levels = c("non_lesional", "lesional"))
pat <- factor(sub$patient)

# ---- the filters to try -------------------------------------------------
filters <- list(
  "filterByExpr (default)" = function(y, g)
      filterByExpr(y, group = g),
  "filterByExpr min.count=5" = function(y, g)
      filterByExpr(y, group = g, min.count = 5),
  "CPM>1 in >=12 samples" = function(y, g)
      rowSums(cpm(y) > 1) >= 12,
  "CPM>0.5 in >=6 samples" = function(y, g)
      rowSums(cpm(y) > 0.5) >= 6,
  "any count > 0 (no filter)" = function(y, g)
      rowSums(y$counts) > 0
)

run_one <- function(filter_name, filter_fn, robust, test_fn_name) {
  y <- DGEList(counts = round(as.matrix(mat)), group = grp)
  keep <- filter_fn(y, grp)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- normLibSizes(y, method = "TMM")
  design <- model.matrix(~ pat + grp)      # the paper's stated design
  y <- estimateDisp(y, design)
  if (test_fn_name == "glmQLFTest") {
    fit <- glmQLFit(y, design, robust = robust)
    res <- glmQLFTest(fit, coef = ncol(design))
  } else {
    fit <- glmFit(y, design)
    res <- glmLRT(fit, coef = ncol(design))
  }
  tt <- topTags(res, n = Inf)$table
  sig <- tt[tt$FDR < FDR_CUT & abs(tt$logFC) >= LFC_CUT, , drop = FALSE]
  data.frame(
    filter = filter_name, robust = robust, test = test_fn_name,
    genes_tested = nrow(y), DEG = nrow(sig),
    up = sum(sig$logFC > 0), down = sum(sig$logFC < 0),
    published = PUBLISHED, difference = nrow(sig) - PUBLISHED,
    stringsAsFactors = FALSE
  )
}

cat("\n=== Grid: filter x dispersion x test, on the paper's stated design ===\n")
rows <- list(); i <- 0
for (fn in names(filters)) {
  for (tst in c("glmQLFTest", "glmLRT")) {
    for (rob in c(TRUE, FALSE)) {
      if (tst == "glmLRT" && rob) next          # robust applies to QL only
      i <- i + 1
      rows[[i]] <- run_one(fn, filters[[fn]], rob, tst)
      r <- rows[[i]]
      cat(sprintf("   %-26s %-10s robust=%-5s  tested %6d  DEG %4d  (%+d vs published)\n",
                  r$filter, r$test, r$robust, r$genes_tested, r$DEG, r$difference))
    }
  }
}
res <- do.call(rbind, rows)
write.csv(res, file.path(outdir, "filter_sensitivity_grid.csv"), row.names = FALSE)

cat("\n=== Closest to the published 40 ===\n")
res <- res[order(abs(res$difference)), ]
print(head(res[, c("filter","test","robust","genes_tested","DEG","difference")], 5),
      row.names = FALSE)

cat(sprintf("\n   range across the grid: %d to %d DEGs\n", min(res$DEG), max(res$DEG)))
cat(sprintf("   does any combination reach %d? %s\n", PUBLISHED,
            if (any(res$DEG == PUBLISHED)) "YES" else "NO"))
cat("\nWritten to ", normalizePath(outdir), "\n", sep = "")
