# 03_differential_expression.R
#
# edgeR differential expression of GSE311770.
#
# WHAT THE SOURCE PAPER STATES (Berrevoet et al. 2026, Front Immunol 17:1829996)
# ------------------------------------------------------------------------------
#   edgeR v4.2.2, TMM, Benjamini-Hochberg, Padj < 0.05 and |log2FC| >= 1, and for
#   the within-patient comparisons a paired design:
#       design <- model.matrix(~patient_id + group)
#   It does not state the gene filter, the test function, or the model used for
#   the three comparisons against healthy controls.
#
# MODELS
# ------
#   paired          ~ patient + tissue        three within-patient contrasts
#   unpaired        ~ 0 + tissue              all six contrasts
#   plate_adjusted  ~ 0 + tissue + plate      sensitivity check
# Controls gave one biopsy each, so they have no patient to block on and the
# paired design cannot apply to them.
#
# FILTER
# ------
# filterByExpr(group = tissue) at every call. The design= form reads a minimum
# group size off the patient coefficients of a paired design and lets through
# thousands of barely expressed genes; script 04 uses group= as well, so the two
# steps test the same genes.
#
# SAMPLE SHEET AND COVARIATES
# ---------------------------
# Built by 02_build_sample_sheet.py. Plate is recovered from the sample names.
# Age and sex are not in the public metadata and cannot be adjusted for; the
# paper reports that patients and controls differ in both.
#
# OUTPUT (all in <outdir>)
#   DE_<contrast>_<model>.csv.gz           keyed by Ensembl ID
#   DE_<contrast>_<model>_symbols.csv.gz   keyed by gene symbol, one row a gene;
#                                          scripts 05 and 07 read these
#   summary.csv                            DEG counts beside the published ones
#   plotted by plots/plot_03_differential_expression.py
#
# Usage
#   Rscript 03_differential_expression.R <counts.tsv.gz> <sample_sheet.csv> \
#           <outdir> <ensembl_to_symbol.csv.gz>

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
  m <- m[!duplicated(m$ensembl_id), ]
  ens2sym <- setNames(m$gene_symbol, m$ensembl_id)
  cat(sprintf("   annotation: %d Ensembl -> symbol pairs\n", length(ens2sym)))
} else {
  # Steps 5 and 7 cannot run without the symbol tables, so stop here and say so
  # rather than let the pipeline fail two steps later.
  stop(sprintf("no annotation table at %s (4th argument)", annot_file))
}

# Write an edgeR table twice: by Ensembl ID, and a symbol-keyed copy in the
# column layout scripts 05 and 07 expect (log2FC, pvalue, padj_BH). Where several
# Ensembl IDs carry one symbol the most significant row is kept, so no gene is
# silently merged.
write_de <- function(tt, stem) {
  sym <- unname(ens2sym[sub("\\..*$", "", tt$gene)])
  gz <- gzfile(file.path(outdir, paste0(stem, ".csv.gz")), "w")
  write.csv(cbind(tt, symbol = sym), gz, row.names = FALSE)
  close(gz)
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
# group=, not design=: see FILTER in the header. On the paired lesional vs
# non-lesional contrast design= kept 17,744 genes where group= keeps 13,918.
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
