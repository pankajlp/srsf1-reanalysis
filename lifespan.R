# The lifespan claim: "a 14% extension of median lifespan (n = 9-10 per group)".
# Data: reproducibility/frailty/frailty_and_survival.csv from the authors' own
# repository (github.com/saschajung/Clock), copied here unchanged.
# Every mouse died, so there is no censoring and the log-rank test reduces to a
# comparison of fully observed lifespans.
set.seed(1)
sink("out/lifespan.log", split = TRUE)

raw <- read.csv("data/frailty_and_survival.csv", fileEncoding = "UTF-8-BOM",
                skip = 1, check.names = FALSE)
s <- raw[, 6:11]; names(s) <- c("mouse_id", "group", "survival_time", "event",
                                "baseline_weight", "death_day")
s <- s[!is.na(s$death_day) & s$mouse_id != "", ]
s <- s[!duplicated(s$mouse_id), ]
cat("mice:", nrow(s), " deaths:", sum(s$event), " censored:", sum(s$event == 0), "\n")
for (g in sort(unique(s$group)))
  cat(sprintf("group %s (n=%d): %s | median %.0f d\n", g, sum(s$group == g),
              paste(sort(s$death_day[s$group == g]), collapse = " "),
              median(s$death_day[s$group == g])))

A <- s$death_day[s$group == "A"]; B <- s$death_day[s$group == "B"]
cat(sprintf("\nmedian ratio A/B = %.3f  (a %.1f%% extension; the paper says 14%%)\n",
            median(A) / median(B), 100 * (median(A) / median(B) - 1)))
cat(sprintf("mean   ratio A/B = %.3f  (%.1f%%)\n",
            mean(A) / mean(B), 100 * (mean(A) / mean(B) - 1)))

# ---- tests -------------------------------------------------------------
cat("\n--- tests ---\n")
w <- wilcox.test(A, B, exact = TRUE)
cat(sprintf("Wilcoxon rank-sum:            p = %.4f\n", w$p.value))
tt <- t.test(A, B)
cat(sprintf("Welch t-test on lifespan:     p = %.4f (diff %.0f d, 95%% CI %.0f to %.0f)\n",
            tt$p.value, diff(rev(tt$estimate)), tt$conf.int[1], tt$conf.int[2]))

# log-rank with no censoring, computed directly
lr <- function(a, b) {
  t <- sort(unique(c(a, b))); O <- E <- V <- 0
  na <- length(a); nb <- length(b)
  for (ti in t) {
    ra <- sum(a >= ti); rb <- sum(b >= ti); n <- ra + rb
    da <- sum(a == ti); db <- sum(b == ti); d <- da + db
    if (n > 1 && d > 0) {
      O <- O + da; E <- E + d * ra / n
      V <- V + d * (ra / n) * (1 - ra / n) * (n - d) / (n - 1)
    }
  }
  chi <- (O - E)^2 / V
  c(chisq = chi, p = pchisq(chi, 1, lower.tail = FALSE))
}
l <- lr(A, B)
cat(sprintf("log-rank (no censoring):      chi2 = %.2f, p = %.4f\n", l["chisq"], l["p"]))

# permutation test on the median ratio itself, the statistic the paper quotes
obs <- median(A) / median(B)
perm <- replicate(20000, {
  p <- sample(c(A, B)); median(p[1:length(A)]) / median(p[-(1:length(A))])
})
cat(sprintf("permutation on median ratio:  p = %.4f (two-sided)\n",
            mean(abs(log(perm)) >= abs(log(obs)))))

# ---- how fragile is the median with n = 9-10? --------------------------
cat("\n--- fragility of the median ---\n")
jk <- sapply(seq_along(A), function(i) median(A[-i]) / median(B))
jk2 <- sapply(seq_along(B), function(i) median(A) / median(B[-i]))
cat(sprintf("drop one treated mouse: extension ranges %.1f%% to %.1f%%\n",
            100 * (min(jk) - 1), 100 * (max(jk) - 1)))
cat(sprintf("drop one control mouse: extension ranges %.1f%% to %.1f%%\n",
            100 * (min(jk2) - 1), 100 * (max(jk2) - 1)))
boot <- replicate(20000, median(sample(A, replace = TRUE)) / median(sample(B, replace = TRUE)))
cat(sprintf("bootstrap 95%% CI on the median ratio: %.3f to %.3f  (%.0f%% to %.0f%% extension)\n",
            quantile(boot, .025), quantile(boot, .975),
            100 * (quantile(boot, .025) - 1), 100 * (quantile(boot, .975) - 1)))

# ---- frailty: their sustained-onset analysis, reproduced ---------------
# Their Frailty.R defines FI = frailty_score / 29 and takes sustained onset as the
# first week at which FI >= 0.18 and stays at or above it at every later
# assessment. Mice that never reach it are dropped from the onset comparison.
f <- raw[, 1:4]; names(f) <- c("mouse_id", "group", "week", "frailty_score")
f$week <- as.numeric(f$week); f$frailty_score <- as.numeric(f$frailty_score)
f <- f[!is.na(f$week) & !is.na(f$frailty_score) & f$mouse_id != "", ]
f <- f[order(f$mouse_id, f$week), ]
f$FI <- f$frailty_score / 29
cat("\n--- frailty ---\n")
cat("observations:", nrow(f), "over weeks", min(f$week), "-", max(f$week),
    "on", length(unique(f$mouse_id)), "mice\n")

onset <- function(week, FI, cut = 0.18) {
  fr <- FI >= cut
  ok <- which(vapply(seq_along(fr), function(i) all(fr[i:length(fr)]), logical(1)))
  if (!length(ok)) return(NA_real_)
  week[min(ok)] * 7
}
on <- do.call(rbind, lapply(split(f, f$mouse_id), function(d)
  data.frame(mouse = d$mouse_id[1], group = d$group[1],
             onset = onset(d$week, d$FI))))
on <- on[!is.na(on$onset), ]
oa <- on$onset[on$group == "A"]; ob <- on$onset[on$group == "B"]
cat(sprintf("mice reaching sustained onset: SRSF1 %d, GFP %d\n", length(oa), length(ob)))
cat(sprintf("mean onset: SRSF1 %.1f d, GFP %.1f d, difference %+.1f d\n",
            mean(oa), mean(ob), mean(oa) - mean(ob)))
cat(sprintf("  t-test (equal variance): p = %.4f   <- the paper's analysis\n",
            t.test(oa, ob, var.equal = TRUE)$p.value))
cat(sprintf("  Welch t-test:            p = %.4f   <- their script reports this too\n",
            t.test(oa, ob)$p.value))
cat(sprintf("  Wilcoxon:                p = %.4f\n", wilcox.test(oa, ob, exact = TRUE)$p.value))
loo <- sapply(seq_len(nrow(on)), function(i) {
  d <- on[-i, ]; t.test(onset ~ group, data = d, var.equal = TRUE)$p.value })
cat(sprintf("  leave one mouse out:     p ranges %.4f to %.4f\n", min(loo), max(loo)))
cat("\nThreshold sensitivity (their four cuts), mean onset difference:\n")
for (cut in c(0.16, 0.18, 0.20, 0.22)) {
  o2 <- do.call(rbind, lapply(split(f, f$mouse_id), function(d)
    data.frame(group = d$group[1], onset = onset(d$week, d$FI, cut))))
  o2 <- o2[!is.na(o2$onset), ]
  a <- o2$onset[o2$group == "A"]; b <- o2$onset[o2$group == "B"]
  cat(sprintf("  FI >= %.2f: SRSF1 %d mice, GFP %d mice, difference %+6.0f d, t-test p = %.3f\n",
              cut, length(a), length(b), mean(a) - mean(b),
              if (length(a) > 1 && length(b) > 1) t.test(a, b, var.equal = TRUE)$p.value else NA))
}
cat("\nThe abstract reports a 44% reduction in frailty progression; the deposited\n")
cat("analysis is an onset delay, and its p-value sits either side of 0.05 depending\n")
cat("on the test and on which mouse is left out.\n")
sink()
