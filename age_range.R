# Where does the predictor's accuracy come from?
#
# On the validation the paper reports (105 samples) the published predictions give
# r = 0.85, MAE = 9.6 y. Those samples span ages 0 to 96. The cDNA screen, however,
# is run in adult fibroblast lines (donors aged 55, 65, 67, 68, 69 and 79), and the
# readout is a shift in predicted age within that range. So the question that
# matters for the screen is not how well the predictor separates infants from
# nonagenarians, but how well it orders ADULTS.
#
# Everything here uses the authors' own published predictions from
# SampleAssignments.csv. Nothing is refitted.
#
# The comparison throughout is against the only honest baseline: predicting the
# mean age of the samples in the band and ignoring expression entirely.
set.seed(1)
sink("out/age_range.log", split = TRUE)

s <- read.csv("data/SampleAssignments.csv", fileEncoding = "UTF-8-BOM")
s$age <- as.numeric(s$Donor_age_years); s$pred <- as.numeric(s$Published_prediction_years)
s <- s[!is.na(s$age) & !is.na(s$pred), ]
rep_val <- s[s$In_reported_validation == "TRUE" | s$In_reported_validation == TRUE, ]
val_all <- s[s$Set == "validation", ]

band <- function(d, lo, hi, tag) {
  d <- d[d$age >= lo & d$age <= hi, ]
  if (nrow(d) < 8) { cat(sprintf("  %-18s n = %3d  (too few)\n", tag, nrow(d))); return(NULL) }
  mae  <- mean(abs(d$age - d$pred))
  base <- mean(abs(d$age - mean(d$age)))          # predict the band's mean age
  r  <- cor(d$age, d$pred); rs <- cor(d$age, d$pred, method = "spearman")
  cat(sprintf("  %-18s n = %3d   r = %6.3f   rho = %6.3f   MAE = %5.2f y   mean-only MAE = %5.2f y   %s\n",
              tag, nrow(d), r, rs, mae, base,
              if (mae < base) sprintf("beats baseline by %.2f y", base - mae) else
                              sprintf("WORSE than baseline by %.2f y", mae - base)))
  data.frame(tag = tag, n = nrow(d), r = r, rho = rs, mae = mae, baseline = base)
}

for (nm in c("validation the paper reports", "whole validation set")) {
  d <- if (nm == "whole validation set") val_all else rep_val
  cat("\n---", nm, "---\n")
  res <- rbind(
    band(d,  0, 200, "all ages"),
    band(d, 18, 200, "18 and over"),
    band(d, 30, 200, "30 and over"),
    band(d, 40, 200, "40 and over"),
    band(d, 50, 200, "50 and over"),
    band(d, 50,  85, "50 to 85"),
    band(d, 55,  79, "55 to 79 (screen lines)"))
  if (nm == "validation the paper reports") write.csv(res, "out/age_bands.csv", row.names = FALSE)
}

# Does the correlation in the adult band differ from zero at all?
cat("\n--- adults only, the reported validation ---\n")
ad <- rep_val[rep_val$age >= 30, ]
ct <- cor.test(ad$age, ad$pred)
cat(sprintf("n = %d, ages %.0f-%.0f: r = %.3f, 95%% CI %.3f to %.3f, p = %.3f\n",
            nrow(ad), min(ad$age), max(ad$age), ct$estimate,
            ct$conf.int[1], ct$conf.int[2], ct$p.value))
cts <- cor.test(ad$age, ad$pred, method = "spearman", exact = FALSE)
cat(sprintf("Spearman rho = %.3f, p = %.3f\n", cts$estimate, cts$p.value))
cat(sprintf("sd of predicted age among these adults: %.1f y\n", sd(ad$pred)))
cat(sprintf("sd of true age among these adults:      %.1f y\n", sd(ad$age)))

# How wide is the predictor's own noise? Samples from one donor share a true age,
# so the spread of predictions within a line is measurement error. Only Coriell-style
# IDs (AG/GM/AGxxxx) are used: labels such as "Fibroblast" (151 samples) or
# "dermalfibroblast" pool many donors and would overstate the spread.
cat("\n--- spread of predictions within a single donor (pure error) ---\n")
s$is_donor <- grepl("^(AG|GM)[0-9]{4,}", s$Line)
cat("lines with an unambiguous Coriell donor ID:", length(unique(s$Line[s$is_donor])),
    "of", length(unique(s$Line)), "\n")
w <- do.call(rbind, lapply(split(s[s$is_donor, ], droplevels(factor(s$Line[s$is_donor]))), function(d) {
  if (nrow(d) < 3) return(NULL)
  data.frame(line = d$Line[1], age = d$age[1], n = nrow(d),
             sd = sd(d$pred), range = diff(range(d$pred)),
             mean_pred = mean(d$pred))
}))
if (!is.null(w)) {
  w <- w[order(-w$n), ]
  cat(sprintf("%d such lines with 3+ samples: median within-donor sd = %.1f y, median range = %.1f y\n",
              nrow(w), median(w$sd), median(w$range)))
  print(w, row.names = FALSE, digits = 3)
  write.csv(w, "out/within_line_spread.csv", row.names = FALSE)
  cat(sprintf("\nThe paper reports a ~26-year rejuvenation for SRSF1, read out from n = 2 per\nline. A two-sample mean from a donor whose within-donor sd is %.1f y carries a\nstandard error of about %.1f y, so a 26-year shift is roughly %.1f standard errors.\n",
              median(w$sd), median(w$sd) / sqrt(2), 26 / (median(w$sd) / sqrt(2))))
}
sink()
