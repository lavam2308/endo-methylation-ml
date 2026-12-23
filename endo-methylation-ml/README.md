# Knowledge-driven 8-gene methylation panel vs black-box model for endometriosis

Can a small panel of literature-chosen genes classify endometriosis from
eutopic endometrium DNA methylation as well as a genome-wide "black-box"
model, and does either add anything beyond basic clinical covariates?

## Data
**GSE223817** (Mortlock et al. 2023, *Commun Biol*, doi:10.1038/s42003-023-05070-z):
Illumina EPIC (GPL21145) methylation of eutopic endometrium,
984 samples: 637 endometriosis, 347 controls, from 4 recruitment sites.
We use the authors' normalised M-values. Raw IDATs were not reprocessed.

## Gene panel (chosen before looking at the data)
From Ducreux et al. 2025 (*Clin Epigenetics*, doi:10.1186/s13148-025-01828-w),
eutopic endometrium vs control results:

| Gene | Reported change in eutopic endometrium |
|---|---|
| HOXA10 | hypermethylated (best supported) |
| HOXA11 | hypermethylated, exon I |
| PGR | hypermethylated / conflicting (very low quality) |
| PTGS2 | hypomethylated |
| TWIST1 | hypomethylated |
| RASSF1 | hypermethylated |
| H19 | hypomethylated |
| IL12B | hypomethylated |

Genes reported in the same dataset's own analysis (e.g. ELAVL4, TNPO2) were
deliberately **not** used, to avoid circular selection.

## Design
| Model | Features | Learner |
|---|---|---|
| C: covariates only | age, cycle phase, array batch, ancestry | logistic regression |
| A: 8-gene panel | covariates + 8 gene scores (mean M-value of promoter island/shore CpGs) | logistic regression |
| B: black box | covariates + 10,000 most variable CpGs (picked inside each training fold) | elastic-net logistic regression, penalty tuned by inner 3-fold CV |

* **Primary CV:** leave-one-site-out (train on 3 sites, test on the held-out site).
* **Secondary CV:** stratified 5-fold (balanced by disease and site).
* All three models use identical folds. Imputation, scaling, CpG selection and
  penalty tuning are fitted on training folds only.
* **Metrics:** pooled out-of-fold AUC with 2,000-sample bootstrap 95% CI;
  DeLong test for paired AUC differences (DeLong et al. 1988, *Biometrics* 44:837-845);
  AUC per held-out site and per cycle phase.

## Probe filtering
Removed: cross-reactive probes, probes with a variant at the CpG or
single-base-extension site, probes with a probe-body variant at allele
frequency >= 5% (all from Pidsley et al. 2016, *Genome Biol*,
doi:10.1186/s13059-016-1066-1), and chrX/chrY probes.
759,345 -> 664,228 CpGs.

## How to run
```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
bash scripts/00_download.sh          # ~3.2 GB
python scripts/01_sample_table.py
python scripts/02_filter_and_load.py # ~5 min, needs ~6 GB RAM
python scripts/03_gene_panel.py
python scripts/04_models.py          # ~20 min on 4 cores
python scripts/05_evaluate.py
```

## Results
All numbers are pooled out-of-fold AUCs (95% bootstrap CI), n = 984.

| Model | Leave-one-site-out (primary) | Stratified 5-fold |
|---|---|---|
| C: covariates only | 0.39 (0.36-0.43) | 0.58 (0.54-0.62) |
| A: 8-gene panel + covariates | 0.39 (0.36-0.43) | 0.56 (0.53-0.60) |
| B: black box + covariates | 0.53 (0.49-0.57) | 0.63 (0.59-0.66) |

DeLong tests (AUC difference, p): panel vs black box -0.135 (p<0.001, LOSO) and
-0.064 (p=0.005, 5-fold); panel vs covariates 0.000 (p=0.99, LOSO) and -0.018
(p=0.03, 5-fold). Full tables: `results/auc_summary.csv`, `results/delong_tests.csv`,
`results/auc_by_site.csv`, `results/auc_by_phase.csv`.

![ROC, leave-one-site-out](results/roc_leave_one_site_out.png)

**Interpretation**
1. **No model discriminates usefully.** The best primary-analysis AUC is 0.53
   and its CI includes 0.5. This agrees with the original study, which found
   no genome-wide case-control methylation difference in eutopic endometrium.
2. **The 8-gene panel adds nothing beyond covariates** in either CV scheme.
3. **The black box beats the panel**, but under leave-one-site-out it is barely
   above chance. Its higher 5-fold AUC (0.63) shrinks to 0.53 when a whole site
   is held out, which points to site-specific signal (recruitment, batch,
   shared normalisation) rather than transferable disease biology.
4. **Covariates-only AUC below 0.5 under leave-one-site-out.** A post-hoc check
   (not pre-specified) shows covariate-disease associations differ by site:
   controls are about 5 years older than cases at Site_1 but not at the other
   sites, and the batch-disease association reverses between Site_1 and the
   rest. A model trained on three sites therefore mis-ranks the fourth. This
   is why site-held-out validation matters.
5. **Penalty tuning was unstable**: the chosen elastic-net strength varied
   between folds and was often the weakest value tried (alpha = 0.3), with
   ~8,000-9,700 of 10,000 CpGs kept, consistent with weak, diffuse signal.

## Limitations
See [docs/limitations.md](docs/limitations.md).
