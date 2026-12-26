# SRSF1 aging screen — independent reanalysis

An independent check of the statistics in Plesa AM, Jung S, Wang HH, *et al.*,
"Transcriptomic reprogramming screen identifies SRSF1 as a regulator of aging",
*Nature Aging* **6**, 2057–2073 (2026),
doi:[10.1038/s43587-026-01234-8](https://doi.org/10.1038/s43587-026-01234-8).

**[FINDINGS.md](FINDINGS.md) has the results.** In short: the 14% mouse lifespan
extension reproduces and is robust, and SRSF1's effect in the screen is a genuine
outlier that clears a corrected threshold in four of five fibroblast lines. The
transcriptomic age predictor's reported accuracy, though, comes from the wide age
span of its validation set — among donors aged 30 and over it does worse than predicting the
mean age — and two of the other reported hits do not reach significance in the
authors' own published predictions.

Done by a data scientist reanalysing published datasets independently, in his own
time. Nothing here is a claim of misconduct: the lab's reproducibility package is
unusually complete, and most of this analysis was only possible because of it.

## Data

Everything is public. `./get_data.sh` fetches:

| Source | What |
|---|---|
| GEO GSE325735 | the screen's RNA-seq counts, human and mouse |
| GEO GSE113957 | the fibroblast cohort the predictor is trained on (Fleischer et al. 2018) |
| HGNC | Ensembl-to-symbol map, to join the two |

Three files come from the authors' own repository,
[github.com/saschajung/Clock](https://github.com/saschajung/Clock), and are copied
into `data/` unchanged: `SampleAssignments.csv`,
`AllPreds_AgeGeneDox_Procs1-7.rds` and `frailty_and_survival.csv`.

## Running it

```bash
./get_data.sh
Rscript install_packages.R     # installs edgeR and limma into ./Rlib, if needed
./run_all.sh
```

Logs and tables land in `out/`. Needs R with `limma` and `edgeR`; set
`R_LIBS_USER` if they live in a local library. Ridge regression and forward
selection are implemented directly, so `glmnet` is not required.

| Script | What it does |
|---|---|
| `reported_validation.R` | the published predictor's accuracy, by set and by donor independence |
| `age_range.R` | where that accuracy comes from: accuracy within adult age bands, and within-donor noise |
| `screen_hits.R` | the screen's hit threshold against chance, and where SRSF1 and the other eight hits sit |
| `lifespan.R` | the mouse lifespan and frailty claims |
| `predictor_validation.R` | what the preprint's *described* selection protocol would have produced (a demonstration about protocols; the published model does not use it) |

`out/samples.tsv` is a parsed sample table for GSE325735, built from the series
metadata by `samples.py`.
