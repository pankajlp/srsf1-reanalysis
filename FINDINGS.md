# Reanalysis of Plesa et al., *Nature Aging* 2026 (SRSF1)

**Paper:** Plesa AM, Jung S, Wang HH, *et al.* "Transcriptomic reprogramming screen
identifies SRSF1 as a regulator of aging." *Nat Aging* **6**, 2057–2073 (2026).
doi:[10.1038/s43587-026-01234-8](https://doi.org/10.1038/s43587-026-01234-8) (PMID 42875585).
Preprint: [bioRxiv 2023.11.13.566787](https://doi.org/10.1101/2023.11.13.566787).

**Material used:** GEO [GSE325735](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE325735)
(839 RNA-seq samples), [GSE113957](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE113957)
(the fibroblast cohort the predictor is trained on), and the authors' own code and
reproducibility package at [github.com/saschajung/Clock](https://github.com/saschajung/Clock),
which deposits the fitted model, the frozen SVA objects, the sample-level
train/validation assignment with published predictions, and the raw mouse frailty
and survival measurements.

**Scope.** This assesses the statistics behind three things: the transcriptomic age
predictor, the cDNA screen that nominated SRSF1, and the mouse lifespan and frailty
results. It does not assess the cell-biology assays (senescence, proteasome,
collagen, ROS, wound healing, muscle regeneration) or the *C. elegans* work.

**Bottom line.** The central claim survives. The 14% median lifespan extension
reproduces exactly from the authors' own data and is robust. SRSF1's effect on the
screen readout is large and consistent, and it clears a Bonferroni-corrected
threshold in four of five fibroblast lines, so it does not depend on the paper's
loose hit threshold. Two things do not hold up: the predictor's accuracy is
produced almost entirely by the wide age span of its validation set, and among
donors aged 30 and over it carries little usable signal; and several of the other nine reported
hits do not reach significance in the authors' own published predictions.

---

## 1. The mouse lifespan claim reproduces and is robust

From `frailty_and_survival.csv` in the authors' repository. Nineteen mice,
group A = SRSF1 (n = 10), group B = GFP (n = 9), confirmed by their `Frailty.R`.
No censoring: every mouse died.

| | SRSF1 | GFP |
|---|---|---|
| lifespan (days) | 778 818 851 872 872 900 901 925 959 972 | 617 699 718 721 778 785 799 806 865 |
| median | 886 | 778 |

Median ratio 1.139, a **13.9% extension**, matching the stated 14%.

| Test | Result |
|---|---|
| Log-rank (no censoring) | chi2 = 13.81, **p = 0.0002** |
| Wilcoxon rank-sum | p = 0.0007 |
| Welch t-test | p = 0.0007, difference 131 d (95% CI 65–196) |
| Permutation on the median ratio itself | p = 0.0076 |
| Leave one mouse out | extension stays between 12.1% and 18.2% |
| Bootstrap 95% CI on the median ratio | 8% to 29% extension |

With 9 and 10 mice the confidence interval is wide, but the effect is not fragile:
no single animal drives it, and three different tests agree. This is a real result.

## 2. Frailty is marginal, and the authors say so themselves

The abstract reports frailty progression "reduced by 44%". The analysis behind it,
in their `Frailty.R`, is a delay in the onset of sustained frailty — the first week
at which FI = score/29 reaches 0.18 and stays there. Reproducing it from the raw
measurements gives their numbers exactly: **+127.8 days**, equal-variance t-test
p = 0.0315, **Welch p = 0.0668**, Wilcoxon p = 0.0381, leave-one-out p = 0.0083–0.0877.
Publishing the non-significant Welch value next to the significant one is more
candid than most papers manage.

Two things temper the claim. The comparison rests on the mice that reach onset at
all, which at their chosen cut is **6 SRSF1 against 4 GFP**. And the threshold
matters:

| Frailty cut | SRSF1 / GFP mice | onset difference | t-test p |
|---|---|---|---|
| FI >= 0.16 | 6 / 6 | +110 d | 0.044 |
| FI >= 0.18 (used) | 6 / 4 | +128 d | 0.032 |
| FI >= 0.20 | 6 / 3 | +119 d | 0.074 |
| FI >= 0.22 | 3 / 3 | +147 d | 0.134 |

The direction is consistent at every cut, but significance is not, and the "44%"
in the abstract is a rate statement for what the deposited code analyses as an
onset delay.

## 3. The predictor's accuracy comes from its age span, not from measuring aging

Scored on the authors' own published predictions, with no refitting:

| Sample set | n | r | R² | MAE |
|---|---|---|---|---|
| training set | 306 | 0.987 | 0.974 | 3.29 y |
| validation set, all | 158 | 0.829 | 0.686 | 11.31 y |
| the validation the paper reports | 105 | 0.848 | 0.720 | 9.63 y |

Held-out error is about three times the training error, which is ordinary. The
problem appears when the validation set is cut by age. The honest comparison is
against predicting the mean age of the band and ignoring expression entirely:

| Age band (reported validation) | n | r | rho | MAE | mean-only MAE |
|---|---|---|---|---|---|
| all ages | 105 | 0.848 | 0.785 | 9.63 y | 25.79 y |
| 18 and over | 83 | 0.649 | 0.577 | 11.76 y | 17.02 y |
| 30 and over | 67 | 0.201 | 0.313 | 12.28 y | **9.50 y** |
| 50 and over | 57 | 0.227 | 0.367 | 10.14 y | **6.15 y** |
| 55 to 79 (the screen's own lines) | 53 | 0.455 | 0.445 | 8.88 y | **5.35 y** |

The predictor beats the constant across all adults (18 and over), but in every band
starting at age 30 or later its absolute error is *larger* than the constant's. Among the 67 adults aged 32–87 its correlation with age is r = 0.201
(95% CI −0.041 to 0.421, p = 0.102; Spearman rho = 0.313, p = 0.010). The
headline r = 0.85 is earned by telling children from the elderly.

Two things keep this from being fatal. The mean-only baseline is privileged: it is
told the band, and it gets harder to beat the narrower the band is — a predictor
with an honest 4-year error at every age would also lose inside a 10-year window.
So this comparison is not a verdict on the model; it says the predictor's error is
larger than the spread of what is being compared, which is what matters when it is
used as a readout in that band. And on the specific donor lines used in the screen the predictor is
well calibrated — mean predicted age 77.3 for a 79-year donor, 53.2 for 55, 67.0
for 69, 66.9 for 68 — with a within-donor standard deviation of about 5 years
across 6 Coriell lines with 3 or more samples. So it is a usable relative readout
on those lines even though it orders adults poorly in general.

This is also not a modelling fault, which is worth saying plainly. Building a
predictor from scratch on the same training cohort (GSE113957, 143 donors aged
1-96), selecting genes and fitting ridge regression inside each outer
cross-validation fold so that nothing about a held-out donor informs its own
prediction, gives out-of-fold r = 0.85 and a mean absolute error of 12.2 years
across the full span — close to the published model — and it fails the same way,
losing to the band's own mean from a 40-year window downward. For contrast, four
published DNA methylation clocks applied to a 656-adult blood cohort (GSE40279)
keep an error of 2.3 to 5.5 years at every band width tested and still beat the
band mean in windows of 10 to 30 years. So what the comparison exposes is the
resolution available from fibroblast expression as an age readout, not the way
this particular model was fitted.

A separate check, `predictor_validation.R`, shows why the published pipeline's
design matters. The preprint describes choosing the predictor's genes by stepwise
AIC against sample age *before* validation. Emulating that on the training cohort
and then cross-validating only the fit gives r = 0.963, MAE 6.25 y on real ages —
and on **randomly permuted ages**, where there is no age signal at all, the same
scheme still returns median R² = 0.751 over ten permutations (range 0.69–0.86).
Nested validation, reselecting genes inside each fold, gives MAE 14.5 y on real
data and r = −0.04 on permuted. The published model does not do this: its genes
come from seven pre-specified processes, and the authors exclude 53 validation
samples precisely because they were used in process selection. The demonstration
is about the protocol, not about their model.

## 4. The screen's hit threshold is too permissive, but SRSF1 does not need it

A hit is declared at |z| > 1.65, uncorrected, on the shift in predicted age. In the
authors' published predictions this covers 97 cDNAs across 5 lines, 262
comparisons. A nominal 0.05 threshold over 262 comparisons expects about 13 hits
in one direction by chance; a Bonferroni correction would require |z| > 3.73.

The distribution is also not centred: **63 cDNAs raise predicted age** at |z| > 1.65
and only 10 lower it. Most perturbations make these cells look older, so the
chance arithmetic cuts both ways and the nominal threshold is not a sound filter.

Against that background SRSF1 stands out sharply:

| Line | n | age effect | z |
|---|---|---|---|
| AG06294A | 4 | −5.6 y | −0.32 |
| AG09697 | 2 | −27.9 y | **−4.53** |
| AG12657 | 4 | −22.3 y | **−5.33** |
| AG13369 | 2 | −29.1 y | **−6.92** |
| AG16359 | 4 | −19.7 y | **−4.64** |

Four of five lines clear the Bonferroni threshold, effects of −20 to −29 years
match the stated ~26-year rejuvenation, and SRSF1 ranks first or second out of 92
and 93 cDNAs in the two large lines. The only failure, AG06294A, is the line whose
control samples have a standard deviation of 17.6 years against 4.2 for the
others. SRSF1 is a genuine outlier and the loose threshold is not what put it
there.

## 5. Several of the other reported hits do not reproduce

The paper names nine genes with "a significant age reversal in at least one NHDF
line". Recomputed from the authors' published predictions against the per-line
mTagBFP2 controls:

| Gene | z by line | Reaches z < −1.65 anywhere? |
|---|---|---|
| SRSF1 | −0.32, −4.53, −5.33, −6.92, −4.64 | yes, in four lines |
| WDTC1 | +0.79, −1.21, −1.20, +1.80, −3.25 | once, while moving the other way elsewhere |
| RNASEL | +0.52, −1.41, +0.48, +0.46, −0.49 | **no** |
| SLC2A13 | +0.23, −0.49, +0.30, −0.02, −1.39 | **no** |
| ACTG1, NPM1, P4HB, SIRT1, SUMO1 | all positive, several at z > 3 | they *raise* predicted age here |

ESR1, reported as robustly increasing transcriptomic age, gives +0.51, +0.16, +2.04 —
significant in one line only. The caveat is that these z-scores use the per-line
control standard deviation, and the paper's own z may be computed differently; the
published predictions do not come with the original per-line z-scores. But for
RNASEL and SLC2A13 the age effects are within a couple of years of control in every
line, which no reasonable normalisation turns into a significant reversal.

## 6. The reproducibility package deserves saying out loud

The authors deposit the fitted h2o model, the frozen SVA objects, the gene lengths,
the definitive 306/158 train-validation assignment, the published prediction for
every sample, a script that re-applies the model and checks it against those
predictions to within 1e-7 years, and the raw frailty and survival measurements.
They record R and package versions, and flag that `stats::density()` changed in
R 4.4.0 in a way that perturbs the SVA step. Section 5 above was only possible
because of this. Most of the papers reanalysed in this series provide nothing
comparable.

## Summary

| Claim | Status |
|---|---|
| 14% median lifespan extension in aged mice | **Reproduces**; log-rank p = 0.0002, robust to leaving any mouse out |
| 44% reduction in frailty progression | Marginal: +128 d onset delay on 6 vs 4 mice, p = 0.03–0.13 across tests and thresholds |
| Predictor accuracy (R² 0.96, MAE ~4 y) | Training-set figure; held-out MAE is 9.6–11.3 y |
| Predictor measures aging among donors aged 30 and over | **Not supported**: worse than a constant in every band from age 30 up |
| Predictor usable as a relative readout on the screen's lines | Supported; within-donor sd about 5 y, well calibrated |
| Screen threshold \|z\| > 1.65 identifies hits | **Not supported**: uncorrected over 262 comparisons, and 63 cDNAs pass it upward |
| SRSF1 is a genuine outlier in the screen | **Supported**; clears Bonferroni in four of five lines |
| The other eight hits | RNASEL and SLC2A13 do not reproduce; WDTC1 and ESR1 are single-line |

## Not checked

- The cell-biology assays and the *C. elegans* lifespan work.
- The EPIC methylation series (GSE326022), which no claim above depends on.
- Whether the published per-line z-scores match those recomputed in section 5; the
  original z-scores are not in the deposited material.
