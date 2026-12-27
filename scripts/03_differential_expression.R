# 03_differential_expression.R
#
# A faithful edgeR differential expression of the GSE311770 differential expression, to sit
# beside the exploratory 02_disease_vs_healthy.py rather than replace it.
#
# WHY THIS EXISTS
# ---------------
# Script 02 used library-size CPM, log2(CPM+1) and a limma-trend style moderated
# t-test. The published analysis (Berrevoet et al., medRxiv 2025.11.21.25340665)
# used edgeR v4.2.2 with TMM normalization, Benjamini-Hochberg correction and
# thresholds of Padj < 0.05 AND |log2FC| >= 1. Those are different pipelines and
# should not be presented as the same thing.
#
# WHAT THE PAPER DOES AND DOES NOT SAY
# ------------------------------------
#   stated:     edgeR v4.2.2, TMM, BH, Padj < 0.05 and |log2FC| >= 1,
#               STAR to GRCh38 Ensembl release 112
#   NOT stated: the design formula, and the gene filtering
#
# So a paired design with patient as a blocking factor is an inference, not a
# documented fact. It also cannot apply to the three comparisons against healthy
# controls, because controls are unrelated people with no patient to block on:
# a ~patient + group model there is rank-deficient. This script therefore runs
# BOTH a paired and an unpaired model for the three within-patient comparisons
# and reports which one reproduces the published counts.
#
# SAMPLE SHEET
# ------------
# Built by 02_build_sample_sheet.py from the count-matrix column names and
# checked against the GEO sample titles. Two things it fixes:
#   * VP-008_01 and VP-008-01-X are SEPARATE subjects in GEO, not one patient
#     with a suffix. Keeping them apart gives 28 vitiligo patients, which is the
#     number the paper reports. The earlier parser merged them and then silently
#     dropped the duplicate rows.
#   * The leading index and trailing well position in each column name encode
#     two 96-well plates, filled in opposite directions (plate 1 from column 12
#     downward, plate 2 from column 1 upward). This recovers a batch variable
#     that is not in the GEO metadata and that the paper does not model.
#
# COVARIATES
# ----------
# GEO carries only "tissue: skin" per sample. Age and sex are NOT in the public
# metadata, so they cannot be adjusted for here. The paper's own Table 1 reports
# that patients and controls differ in age and sex, and the paper does not
# adjust for either. Plate CAN be recovered and is tested as a sensitivity
# analysis.
#
# OUTPUT
#   results/03_differential_expression/DE_<contrast>_<model>.csv    full results per contrast per model
#   results/03_differential_expression/summary.csv                  DEG counts vs the published counts
#
# Usage
#   Rscript 03_differential_expression.R <counts.tsv.gz> <sample_sheet.csv> <outdir>

suppressPackageStartupMessages({
  library(edgeR)
})

args <- commandArgs(trailingOnly = TRUE)
counts_file <- args[1]
sheet_file  <- args[2]
outdir      <- if (length(args) >= 3) args[3] else "results/03_differential_expression"
annot_file  <- if (length(args) >= 4) args[4] else "../data/annotation/ensembl_to_symbol.csv.gz"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# Ensembl -> symbol map, for the display copies written beside each table.
# All statistics stay on Ensembl IDs; symbols are labels only. Scripts 05 and 07
# read the *_symbols.csv.gz copies, so without this step the pipeline stops here.
ens2sym <- NULL
if (file.exists(annot_file)) {
  m <- read.csv(gzfile(annot_file), stringsAsFactors = FALSE)
  ens2sym <- setNames(m$gene_symbol, m$ensembl_id)
  cat(sprintf("   annotation: %d Ensembl -> symbol pairs\n", length(ens2sym)))
} else {
  cat(sprintf("   WARNING: no annotation at %s; symbol copies will be skipped\n",
              annot_file))
}

# Write an edgeR table twice: by Ensembl ID, and a symbol-keyed copy in the
# column layout scripts 05 and 07 expect (log2FC, pvalue, padj_BH). Where several
# Ensembl IDs carry one symbol the most significant row is kept, so no gene is
# silently merged.
write_de <- function(tt, stem) {
  write.csv(tt, file.path(outdir, paste0(stem, ".csv")), row.names = FALSE)
  if (is.null(ens2sym)) return(invisible(NULL))
  g   <- sub("\\..*$", "", tt$gene)
  sym <- unname(ens2sym[g])
  ok  <- !is.na(sym) & nzchar(sym)
  s   <- tt[ok, ]
  s$symbol <- sym[ok]
  s <- s[order(s$PValue), ]
  s <- s[!duplicated(s$symbol), ]
  out <- data.frame(row.names = s$symbol,
                    log2FC = s$logFC, pvalue = s$PValue, padj_BH = s$FDR,
                    mean_log2cpm = s$logCPM, ensembl = s$gene)
  gz <- gzfile(file.path(outdir, paste0(stem, "_symbols.csv.gz")), "w")
  write.csv(out, gz)
  close(gz)
  invisible(NULL)
}

FDR_CUT <- 0.05
LFC_CUT <- 1

# published counts, from the paper's results text
published <- c("lesional_vs_healthy_control" = 320,
               "perilesional_vs_healthy_control" = 92,
               "non_lesional_vs_healthy_control" = 124,
               "lesional_vs_non_lesional" = 40,
               "lesional_vs_perilesional" = 15,
               "perilesional_vs_non_lesional" = 0)

cat("=== Load ===\n")
cnt <- read.delim(gzfile(counts_file), row.names = 1, check.names = FALSE)
ss  <- read.csv(sheet_file, stringsAsFactors = FALSE)
stopifnot(all(ss$sample %in% colnames(cnt)))
cnt <- cnt[, ss$sample]
ss$tissue  <- factor(ss$tissue)
ss$patient <- factor(ss$patient)
ss$plate   <- factor(ss$plate)
cat(sprintf("   %d genes x %d samples\n", nrow(cnt), ncol(cnt)))
print(table(ss$tissue))
cat(sprintf("   %d vitiligo patients, %d controls\n",
            length(unique(ss$patient[ss$tissue != "healthy_control"])),
            sum(ss$tissue == "healthy_control")))
cat("   tissue x plate:\n")
print(table(ss$tissue, ss$plate))
cat(sprintf("   chi-square, tissue vs plate: p = %.4f\n",
            suppressWarnings(chisq.test(table(ss$tissue, ss$plate))$p.value)))

# ---------------------------------------------------------------- unpaired fit
cat("\n=== Model A: unpaired, ~0 + tissue (all 105 samples) ===\n")
y <- DGEList(counts = round(as.matrix(cnt)), group = ss$tissue)
design <- model.matrix(~ 0 + tissue, data = ss)
colnames(design) <- levels(ss$tissue)
# filterByExpr takes group=, not design=. On a blocked design the design= form
# infers a tiny minimum group size from the patient coefficients and under-filters
# badly: on the paired lesional-vs-non-lesional contrast it kept 17,744 genes
# where group= keeps 13,918, and that alone tripled the DEG count. Script 04 uses
# group=, so the design= form here also made the two scripts disagree.
keep <- filterByExpr(y, group = ss$tissue)
cat(sprintf("   filterByExpr keeps %d of %d genes\n", sum(keep), length(keep)))
y <- y[keep, , keep.lib.sizes = FALSE]
y <- normLibSizes(y, method = "TMM")
y <- estimateDisp(y, design)
fit <- glmQLFit(y, design)
cat(sprintf("   common dispersion %.4f, BCV %.3f\n", y$common.dispersion,
            sqrt(y$common.dispersion)))

run_contrast <- function(fit, cmat, name, model, genes_universe) {
  qlf <- glmQLFTest(fit, contrast = cmat)
  tt  <- topTags(qlf, n = Inf)$table
  tt$gene <- rownames(tt)
  sig <- sum(tt$FDR < FDR_CUT & abs(tt$logFC) >= LFC_CUT)
  up  <- sum(tt$FDR < FDR_CUT & tt$logFC >= LFC_CUT)
  write_de(tt, sprintf("DE_%s_%s", name, model))
  data.frame(contrast = name, model = model, genes_tested = genes_universe,
             DEG = sig, up = up, down = sig - up)
}

mk <- function(a, b) {
  v <- setNames(rep(0, ncol(design)), colnames(design))
  v[a] <- 1; v[b] <- -1; v
}

res <- list()
pairs <- list(c("lesional", "healthy_control"),
              c("perilesional", "healthy_control"),
              c("non_lesional", "healthy_control"),
              c("lesional", "non_lesional"),
              c("lesional", "perilesional"),
              c("perilesional", "non_lesional"))
for (p in pairs) {
  nm <- paste0(p[1], "_vs_", p[2])
  res[[length(res) + 1]] <- run_contrast(fit, mk(p[1], p[2]), nm, "unpaired",
                                         sum(keep))
}

# ------------------------------------------------------------------ paired fit
cat("\n=== Model B: paired, ~patient + tissue (within-patient contrasts only) ===\n")
cat("   Only patients that supplied BOTH tissues of a contrast can contribute.\n")
for (p in list(c("lesional", "non_lesional"),
               c("lesional", "perilesional"),
               c("perilesional", "non_lesional"))) {
  sub <- ss[ss$tissue %in% p, ]
  tab <- table(sub$patient, sub$tissue)
  both <- rownames(tab)[rowSums(tab[, p, drop = FALSE] > 0) == 2]
  sub <- sub[sub$patient %in% both, ]
  sub$patient <- droplevels(sub$patient)
  sub$tissue  <- factor(as.character(sub$tissue), levels = c(p[2], p[1]))
  nm <- paste0(p[1], "_vs_", p[2])
  cat(sprintf("   %-34s %d patients with both tissues\n", nm, length(both)))
  ysub <- DGEList(counts = round(as.matrix(cnt[, sub$sample])), group = sub$tissue)
  dsub <- model.matrix(~ patient + tissue, data = sub)
  ksub <- filterByExpr(ysub, group = sub$tissue)   # group=, see note above
  ysub <- ysub[ksub, , keep.lib.sizes = FALSE]
  ysub <- normLibSizes(ysub, method = "TMM")
  ysub <- estimateDisp(ysub, dsub)
  fsub <- glmQLFit(ysub, dsub)
  coefname <- tail(colnames(dsub), 1)
  qlf <- glmQLFTest(fsub, coef = coefname)
  tt <- topTags(qlf, n = Inf)$table
  tt$gene <- rownames(tt)
  sig <- sum(tt$FDR < FDR_CUT & abs(tt$logFC) >= LFC_CUT)
  up  <- sum(tt$FDR < FDR_CUT & tt$logFC >= LFC_CUT)
  write_de(tt, sprintf("DE_%s_paired", nm))
  res[[length(res) + 1]] <- data.frame(contrast = nm, model = "paired",
                                       genes_tested = sum(ksub), DEG = sig,
                                       up = up, down = sig - up)
}

# -------------------------------------------------- plate as a sensitivity term
cat("\n=== Model C: unpaired + plate (sensitivity to the recovered batch) ===\n")
design_p <- model.matrix(~ 0 + tissue + plate, data = ss)
colnames(design_p) <- c(levels(ss$tissue), "plate_2")
keep_p <- filterByExpr(DGEList(round(as.matrix(cnt))), group = ss$tissue)
yp <- DGEList(counts = round(as.matrix(cnt))[keep_p, ], group = ss$tissue)
yp <- normLibSizes(yp, method = "TMM")
yp <- estimateDisp(yp, design_p)
fitp <- glmQLFit(yp, design_p)
mkp <- function(a, b) {
  v <- setNames(rep(0, ncol(design_p)), colnames(design_p))
  v[a] <- 1; v[b] <- -1; v
}
for (p in pairs) {
  nm <- paste0(p[1], "_vs_", p[2])
  qlf <- glmQLFTest(fitp, contrast = mkp(p[1], p[2]))
  tt <- topTags(qlf, n = Inf)$table
  tt$gene <- rownames(tt)
  sig <- sum(tt$FDR < FDR_CUT & abs(tt$logFC) >= LFC_CUT)
  up  <- sum(tt$FDR < FDR_CUT & tt$logFC >= LFC_CUT)
  write_de(tt, sprintf("DE_%s_plate_adjusted", nm))
  res[[length(res) + 1]] <- data.frame(contrast = nm, model = "plate_adjusted",
                                       genes_tested = sum(keep_p), DEG = sig,
                                       up = up, down = sig - up)
}

# ----------------------------------------------------------------- the summary
summ <- do.call(rbind, res)
summ$published <- published[summ$contrast]
summ$difference <- summ$DEG - summ$published
write.csv(summ, file.path(outdir, "summary.csv"), row.names = FALSE)

cat("\n=== DEG counts at Padj < 0.05 and |log2FC| >= 1 ===\n")
wide <- reshape(summ[, c("contrast", "model", "DEG")], idvar = "contrast",
                timevar = "model", direction = "wide")
wide$published <- published[wide$contrast]
print(wide, row.names = FALSE)
cat("\nfull table with direction:\n")
print(summ, row.names = FALSE)
cat(sprintf("\nWritten to %s\n", normalizePath(outdir)))
