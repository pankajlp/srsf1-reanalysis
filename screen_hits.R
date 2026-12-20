# Does the screen's hit list exceed what chance produces?
#
# The screen overexpresses ~95 cDNAs in three adult fibroblast lines and calls a
# hit when the shift in predicted age reaches |z| > 1.65: "Genes with a significant
# effect on the transcriptomic age (|z-score| > 1.65 for 0.05 significance level)"
# (Fig. 2c legend). No correction for the number of cDNAs or lines is described.
# The paper reports nine genes with a significant age reversal in at least one of
# the three lines, plus ESR1 in the other direction.
#
# Predicted ages here are the authors' own published values
# (reproducibility/published_predictions/AllPreds_AgeGeneDox_Procs1-7.rds from
# github.com/saschajung/Clock), not a refit. An earlier attempt to score the
# deposited GSE325735 counts with a rebuilt predictor was abandoned: the paper's
# normalisation is dataset-specific and refers to per-dataset scripts, and a
# cross-platform reconstruction gave control-to-control spreads far larger than
# the effects under test, so it could not settle anything either way.
set.seed(1)
sink("out/screen_hits.log", split = TRUE)

p <- readRDS("data/AllPreds_AgeGeneDox_Procs1-7.rds")
p$age_effect <- p$Preds - p$Line_age
scr <- subset(p, Dox > 0 & gene_symbol != "" & Line_age > 0 & Passage >= 0)
cat("samples with an induced transgene:", nrow(scr), "\n")
cat("lines:", paste(sort(unique(scr$Line)), collapse = ", "), "\n")
cat("cDNAs:", length(unique(scr$gene_symbol)), "\n")

ctrl <- "mTagBFP2"
if (!ctrl %in% scr$gene_symbol) ctrl <- grep("BFP", unique(scr$gene_symbol), value = TRUE)[1]
cat("negative control used:", ctrl, "\n\n")

res <- do.call(rbind, lapply(sort(unique(scr$Line)), function(ln) {
  sub <- scr[scr$Line == ln, ]
  ctl <- sub$age_effect[sub$gene_symbol == ctrl]
  if (length(ctl) < 3) return(NULL)
  s <- sd(ctl); m <- mean(ctl)
  do.call(rbind, lapply(setdiff(unique(sub$gene_symbol), ctrl), function(g) {
    v <- sub$age_effect[sub$gene_symbol == g]
    data.frame(line = ln, gene = g, n = length(v),
               effect = mean(v) - m, z = (mean(v) - m) / s)
  }))
}))
cat("--- control spread per line ---\n")
for (ln in sort(unique(scr$Line))) {
  ctl <- scr$age_effect[scr$Line == ln & scr$gene_symbol == ctrl]
  if (length(ctl) >= 3)
    cat(sprintf("  %-12s n=%2d  age effect mean %6.1f y, sd %5.1f y\n",
                ln, length(ctl), mean(ctl), sd(ctl)))
}

if (!is.null(res)) {
  res <- res[!is.na(res$z), ]
  nline <- length(unique(res$line)); ncd <- length(unique(res$gene))
  cat(sprintf("\ntested here: %d cDNAs x %d lines = %d comparisons\n",
              ncd, nline, nrow(res)))
  cat(sprintf("cDNAs with z < -1.65 in at least one line: %d\n",
              length(unique(res$gene[res$z < -1.65]))))
  cat(sprintf("cDNAs with z >  1.65 in at least one line: %d\n",
              length(unique(res$gene[res$z >  1.65]))))

  cat("\n--- what chance alone gives ---\n")
  pr <- pnorm(-1.65)
  cat(sprintf("P(z < -1.65) per comparison: %.4f\n", pr))
  cat(sprintf("expected age-reducing hits over %d comparisons: %.1f\n", nrow(res), nrow(res) * pr))
  pany <- 1 - (1 - pr)^nline
  cat(sprintf("P(a cDNA is a hit in >=1 of %d lines): %.3f\n", nline, pany))
  cat(sprintf("expected cDNAs significant in >=1 line: %.1f  (the paper reports 9)\n", ncd * pany))
  cat(sprintf("P(>= 9 such cDNAs by chance alone): %.3f\n", 1 - pbinom(8, ncd, pany)))
  cat(sprintf("Bonferroni threshold for %d comparisons at 0.05: |z| > %.2f\n",
              nrow(res), qnorm(1 - 0.05 / (2 * nrow(res)))))
  cat(sprintf("cDNAs passing that threshold in >=1 line: %d\n",
              length(unique(res$gene[abs(res$z) > qnorm(1 - 0.05 / (2 * nrow(res)))]))))

  cat("\n--- SRSF1 ---\n")
  print(res[res$gene == "SRSF1", ], row.names = FALSE, digits = 3)
  for (ln in sort(unique(res$line))) {
    r <- res[res$line == ln, ]; r <- r[order(r$effect), ]
    k <- which(r$gene == "SRSF1")
    cat(sprintf("  %-12s SRSF1 ranks %s of %d by age reduction\n",
                ln, ifelse(length(k), as.character(k), "NA"), nrow(r)))
  }
  cat("\n--- the nine reported hits ---\n")
  hits <- c("SRSF1", "RNASEL", "NPM1", "SUMO1", "ACTG1", "SIRT1", "P4HB", "SLC2A13", "WDTC1", "ESR1")
  h <- res[res$gene %in% hits, ]
  print(h[order(h$gene, h$line), ], row.names = FALSE, digits = 3)
  write.csv(res[order(res$line, res$effect), ], "out/screen_effects.csv", row.names = FALSE)
}
sink()
