# What the preprint's DESCRIBED training protocol would have produced.
#
# NOTE ON SCOPE, read this first. The published Nature Aging model does NOT use
# the protocol tested here. Its genes come from seven pre-specified MBotC
# processes (TrainClock.R, object `priorProcs`), it is fitted with ridge on a
# 306-sample training set and evaluated on 158 held-out samples, and the authors
# exclude 53 of those because they were used in process selection. That is sound,
# and reported_validation.R and age_range.R assess it directly.
#
# This script exists because the preprint describes a different procedure, in
# which the predictor's genes are chosen by stepwise AIC against sample age before
# any validation. The point of running it is to show how much apparent accuracy
# that one change buys, so that a reader can see why the published pipeline's
# design matters. It is a demonstration about a protocol, not a criticism of the
# published model.
#
# Plesa et al. (Nat Aging 2026; preprint 2023.11.13.566787) build a transcriptomic
# age predictor in human fibroblasts and report, in the Extended Data Fig. 1c
# legend, "high correlation (R2=0.96) and low absolute error (MAE=4.2)" -- stated
# there as performance "on training data". The whole cDNA screen is then scored by
# this predictor: a hit is a cDNA whose overexpression lowers predicted age.
#
# Their Methods select the predictor's genes BEFORE any validation:
#   "for each process, the most predictive set of genes was selected by starting
#    from a model with only an intercept, iteratively adding or removing a gene and
#    scoring each iteration using Akaike's Information Criterion by performing
#    linear regression between the current gene set and sample age. In total, 1000
#    iterations were performed for each process. Second, a GLM [...] was trained on
#    all selected genes".
# The cross-validation inside h2o.glm then applies only to the ridge fit, on genes
# already chosen using every sample's age, including the held-out ones.
#
# This script does not reproduce their ontology-based gene sets, which are not in
# the deposited material. It emulates the PROTOCOL on the same training cohort
# (Fleischer et al. 2018, GSE113957, the paper's ref. 2: 143 fibroblast samples,
# ages 1-96) and compares three ways of scoring the SAME pipeline:
#   (a) in-sample fit, selection on all data
#   (b) k-fold CV of the ridge fit only, genes selected once on all data  <- the paper's scheme
#   (c) nested k-fold CV, genes reselected inside each training fold      <- honest
# and repeats (a)-(c) on permuted ages, where any apparent accuracy is leakage.

set.seed(1)
dir.create("out", showWarnings = FALSE)
sink("out/predictor_validation.log", split = TRUE)

NGENE <- 146          # the paper's gene count
NFOLD <- 10           # the paper's "strong" predictor uses 10-fold CV

# ---- training cohort ---------------------------------------------------
fp <- read.delim(gzfile("data/GSE113957_fpkm.txt.gz"), check.names = FALSE)
meta_cols <- 1:8
expr <- as.matrix(fp[, -meta_cols])
rownames(expr) <- fp[["Transcript ID"]]
# column names carry the donor age in several formats: 19yr, 24YR, 31 (bare),
# 2yr3mos, 6ys11mos. Parse years and, where given, months.
parse_age <- function(nm) {
  x <- tolower(nm)
  rest <- sub("^[^_]+_", "", x)
  yr <- suppressWarnings(as.numeric(sub("^(\\d+).*$", "\\1", rest)))
  mo <- rep(0, length(rest))
  hm <- grepl("(\\d+)mos", rest)
  mo[hm] <- as.numeric(sub(".*?(\\d+)mos.*", "\\1", rest[hm]))
  yr + mo / 12
}
age <- parse_age(colnames(expr))
stopifnot(!any(is.na(age)))
cat("training cohort: ", ncol(expr), " samples, ages ", min(age), "-", max(age), "\n", sep = "")

# one sample per donor in this cohort, so donor-level and sample-level folds
# coincide; the leakage tested here is gene selection, not repeated donors.
keep <- rowMeans(expr > 1) > 0.5
X <- log2(expr[keep, ] + 1)
X <- X[apply(X, 1, sd) > 0.1, ]
cat("genes after expression filter:", nrow(X), "\n")
X <- t(X)                                   # samples x genes

# ---- forward selection by AIC -----------------------------------------
# Exact OLS forward selection: after projecting the current design out of y and
# of every candidate, the gene that most reduces RSS is the one with the largest
# absolute correlation with the residual.
forward_select <- function(Xtr, ytr, n_max) {
  n <- nrow(Xtr); chosen <- integer(0)
  Q <- matrix(1 / sqrt(n), n, 1)            # orthonormal basis, starts at intercept
  ry <- ytr - mean(ytr)
  rss <- sum(ry^2); aic <- n * log(rss / n) + 2 * 1; best_aic <- aic; best_k <- 0
  Xr <- scale(Xtr, center = TRUE, scale = FALSE)
  for (k in seq_len(n_max)) {
    num <- as.vector(crossprod(Xr, ry))
    den <- sqrt(colSums(Xr^2) * sum(ry^2))
    cc <- ifelse(den > 0, num / den, 0)
    cc[chosen] <- 0
    j <- which.max(abs(cc))
    chosen <- c(chosen, j)
    # extend the orthonormal basis by the new column, then re-residualise
    v <- Xtr[, j]; v <- v - Q %*% crossprod(Q, v)
    nv <- sqrt(sum(v^2)); if (nv < 1e-8) break
    Q <- cbind(Q, v / nv)
    ry <- ytr - Q %*% crossprod(Q, ytr)
    Xr <- Xtr - Q %*% crossprod(Q, Xtr)
    rss <- sum(ry^2)
    aic <- n * log(max(rss, 1e-12) / n) + 2 * (k + 1)
    if (aic < best_aic) { best_aic <- aic; best_k <- k }
  }
  list(genes = colnames(Xtr)[chosen], aic_best_k = best_k)
}

# ---- ridge, closed form, lambda by internal CV -------------------------
ridge_fit <- function(Xtr, ytr, lambdas = 10^seq(-2, 4, length.out = 25), nf = 5) {
  n <- nrow(Xtr)
  mu <- colMeans(Xtr); sdv <- apply(Xtr, 2, sd); sdv[sdv == 0] <- 1
  Z <- scale(Xtr, mu, sdv); ybar <- mean(ytr)
  fold <- sample(rep_len(seq_len(nf), n))
  err <- sapply(lambdas, function(l) {
    mean(sapply(seq_len(nf), function(f) {
      i <- fold != f
      Zi <- Z[i, , drop = FALSE]; yi <- ytr[i] - mean(ytr[i])
      b <- solve(crossprod(Zi) + l * diag(ncol(Z)), crossprod(Zi, yi))
      mean(abs(Z[!i, , drop = FALSE] %*% b + mean(ytr[i]) - ytr[!i]))
    }))
  })
  l <- lambdas[which.min(err)]
  b <- solve(crossprod(Z) + l * diag(ncol(Z)), crossprod(Z, ytr - ybar))
  list(mu = mu, sdv = sdv, b = b, ybar = ybar, lambda = l)
}
ridge_predict <- function(m, Xnew)
  as.vector(scale(Xnew[, names(m$mu), drop = FALSE], m$mu, m$sdv) %*% m$b + m$ybar)

report <- function(tag, obs, pred) {
  cat(sprintf("%-46s r = %.3f   R2 = %.3f   MAE = %.2f y\n",
              tag, cor(obs, pred), cor(obs, pred)^2, mean(abs(obs - pred))))
  invisible(c(r = cor(obs, pred), mae = mean(abs(obs - pred))))
}

run_all <- function(y, label) {
  cat("\n================ ", label, " ================\n", sep = "")
  sel <- forward_select(X, y, NGENE)
  g <- sel$genes
  cat("genes selected:", length(g), " (AIC optimum at", sel$aic_best_k, "genes)\n")

  # (a) in-sample
  m <- ridge_fit(X[, g, drop = FALSE], y)
  report("(a) in-sample fit, selection on all data", y, ridge_predict(m, X))

  # (b) the paper's scheme: selection once on all data, CV the ridge only
  fold <- sample(rep_len(seq_len(NFOLD), length(y)))
  pb <- numeric(length(y))
  for (f in seq_len(NFOLD)) {
    i <- fold != f
    mf <- ridge_fit(X[i, g, drop = FALSE], y[i])
    pb[!i] <- ridge_predict(mf, X[!i, , drop = FALSE])
  }
  rb <- report("(b) CV of the ridge, genes picked on all data", y, pb)

  # (c) honest: reselect genes inside every training fold
  pc <- numeric(length(y))
  for (f in seq_len(NFOLD)) {
    i <- fold != f
    gf <- forward_select(X[i, , drop = FALSE], y[i], NGENE)$genes
    mf <- ridge_fit(X[i, gf, drop = FALSE], y[i])
    pc[!i] <- ridge_predict(mf, X[!i, , drop = FALSE])
  }
  rc <- report("(c) nested CV, genes reselected per fold", y, pc)
  invisible(list(b = rb, c = rc, genes = g))
}

real <- run_all(age, "real ages")
perm <- run_all(sample(age), "permuted ages (any accuracy here is leakage)")

# ---- is the permuted-age result stable? --------------------------------
cat("\n--- scheme (b) on", 10, "independent age permutations ---\n")
perm_stats <- t(sapply(1:10, function(i) {
  yp <- sample(age)
  g <- forward_select(X, yp, NGENE)$genes
  fold <- sample(rep_len(seq_len(NFOLD), length(yp)))
  pb <- numeric(length(yp))
  for (f in seq_len(NFOLD)) {
    k <- fold != f
    mf <- ridge_fit(X[k, g, drop = FALSE], yp[k])
    pb[!k] <- ridge_predict(mf, X[!k, , drop = FALSE])
  }
  c(r = cor(yp, pb), R2 = cor(yp, pb)^2, mae = mean(abs(yp - pb)))
}))
print(round(perm_stats, 3))
cat(sprintf("median R2 from pure noise under the paper's scheme: %.3f (range %.3f-%.3f)\n",
            median(perm_stats[, "R2"]), min(perm_stats[, "R2"]), max(perm_stats[, "R2"])))

cat("\n--- summary ---\n")
cat(sprintf("real data:     paper's scheme MAE %.2f y  ->  honest MAE %.2f y  (%.1fx worse)\n",
            real$b["mae"], real$c["mae"], real$c["mae"] / real$b["mae"]))
cat(sprintf("permuted ages: paper's scheme MAE %.2f y  ->  honest MAE %.2f y\n",
            perm$b["mae"], perm$c["mae"]))
writeLines(real$genes, "out/selected_genes.txt")
sink()
