# How accurate is the published transcriptomic age predictor on samples whose
# donor it has never seen?
#
# All numbers below come from the authors' own deposited file
# reproducibility/sample_assignment/SampleAssignments.csv (github.com/saschajung/Clock),
# which gives, for each of the 464 eligible fibroblast samples, its set
# (training/validation), whether it is in the validation the paper reports, the
# donor's age, the cell line, and the published predicted age. No model is
# refitted here: this is their predictor, scored on their own assignments.
#
# The question is donor independence. 17 of the 93 cell lines contribute samples
# to BOTH the training and the validation set, so for those samples the predictor
# was fitted on other samples from the same donor, with that donor's age as the
# label. A transcriptomic predictor can reach a low error on such a sample by
# recognising the donor rather than by measuring age.
set.seed(1)
sink("out/reported_validation.log", split = TRUE)

s <- read.csv("data/SampleAssignments.csv", fileEncoding = "UTF-8-BOM")
s$age  <- as.numeric(s$Donor_age_years)
s$pred <- as.numeric(s$Published_prediction_years)
s <- s[!is.na(s$age) & !is.na(s$pred), ]
cat("samples:", nrow(s), " cell lines:", length(unique(s$Line)), "\n")
print(table(s$Set, s$In_reported_validation, dnn = c("set", "in reported validation")))
cat("\nexclusion reasons:\n"); print(table(s$Exclusion_reason))

train_lines <- unique(s$Line[s$Set == "training"])
s$donor_seen <- s$Line %in% train_lines
cat("\ncell lines in both sets:", length(intersect(train_lines, unique(s$Line[s$Set == "validation"]))), "\n")

perf <- function(d, tag) {
  if (nrow(d) < 3) { cat(sprintf("%-52s n = %d, too few\n", tag, nrow(d))); return(invisible(NULL)) }
  r <- cor(d$age, d$pred)
  cat(sprintf("%-52s n = %3d   r = %.3f   R2 = %.3f   MAE = %5.2f y\n",
              tag, nrow(d), r, r^2, mean(abs(d$age - d$pred))))
  invisible(c(n = nrow(d), r = r, mae = mean(abs(d$age - d$pred))))
}

cat("\n--- as reported ---\n")
perf(s[s$Set == "training", ], "training set")
perf(s[s$Set == "validation", ], "validation set, all")
rep_val <- s[s$In_reported_validation == "TRUE" | s$In_reported_validation == TRUE, ]
perf(rep_val, "validation the paper reports")

cat("\n--- the reported validation, split by donor independence ---\n")
a <- perf(rep_val[rep_val$donor_seen, ],  "  donors also in the training set")
b <- perf(rep_val[!rep_val$donor_seen, ], "  donors the model has never seen")

cat("\n--- the whole validation set, split the same way ---\n")
v <- s[s$Set == "validation", ]
perf(v[v$donor_seen, ],  "  donors also in the training set")
perf(v[!v$donor_seen, ], "  donors the model has never seen")

# Age range differs between the two subsets, which on its own changes r.
# Compare like with like: MAE, and r recomputed on age-matched subsamples.
cat("\n--- is the gap explained by a wider age range? ---\n")
for (lab in c(TRUE, FALSE)) {
  d <- rep_val[rep_val$donor_seen == lab, ]
  cat(sprintf("  %-32s ages %.0f-%.0f (sd %.1f), MAE %.2f y\n",
              if (lab) "seen donors" else "unseen donors",
              min(d$age), max(d$age), sd(d$age), mean(abs(d$age - d$pred))))
}
lo <- max(min(rep_val$age[rep_val$donor_seen]), min(rep_val$age[!rep_val$donor_seen]))
hi <- min(max(rep_val$age[rep_val$donor_seen]), max(rep_val$age[!rep_val$donor_seen]))
m <- rep_val[rep_val$age >= lo & rep_val$age <= hi, ]
cat(sprintf("  restricted to the shared age range %.0f-%.0f:\n", lo, hi))
perf(m[m$donor_seen, ],  "    seen donors")
perf(m[!m$donor_seen, ], "    unseen donors")

# A permutation test on the MAE gap, holding the age distribution fixed by
# resampling unseen-donor samples matched to seen-donor ages.
sd_ <- rep_val[rep_val$donor_seen, ]; us <- rep_val[!rep_val$donor_seen, ]
if (nrow(sd_) > 2 && nrow(us) > 2) {
  obs <- mean(abs(us$age - us$pred)) - mean(abs(sd_$age - sd_$pred))
  pool <- rep_val; n1 <- nrow(sd_)
  nul <- replicate(20000, {
    i <- sample(nrow(pool), n1)
    mean(abs(pool$age[-i] - pool$pred[-i])) - mean(abs(pool$age[i] - pool$pred[i]))
  })
  cat(sprintf("\nMAE gap (unseen minus seen) = %.2f y; permutation p = %.4f\n",
              obs, mean(abs(nul) >= abs(obs))))
}
write.csv(s[, c("SampleID", "Line", "age", "pred", "Set", "In_reported_validation",
                "Exclusion_reason", "donor_seen")],
          "out/reported_validation_samples.csv", row.names = FALSE)
sink()
