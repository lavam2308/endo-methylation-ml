"""
Step 4 - Fit the three models with identical cross-validation folds and save
out-of-fold predicted probabilities.

  Model C  "covariates only"  : age, cycle phase, array batch, ancestry (EUR / non-EUR)
  Model A  "8-gene panel"     : covariates + 8 gene scores
  Model B  "black box"        : covariates + genome-wide CpGs
           (the K most variable CpGs, chosen INSIDE each training fold,
            then elastic-net logistic regression)

Recruitment site is NOT a covariate: it is the grouping variable for
the primary cross-validation scheme.

CV schemes (same folds for all three models):
  primary   : leave-one-site-out (train on 3 sites, test on the 4th)
  secondary : stratified 5-fold (folds balanced by disease and site)

Everything that learns from data (imputation, scaling, CpG selection,
penalty strength) is fitted on the training fold only.

Output: results/oof_predictions.csv
"""
import time
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from sklearn.compose import ColumnTransformer
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler

RES = Path("results")
SEED = 2026
K_CPGS = 10_000            # most-variable CpGs kept per training fold for model B
ALPHA_GRID = [10.0, 3.0, 1.0, 0.3]  # elastic-net penalty strengths tried (bigger = stronger)
L1_RATIO = 0.5             # 50% lasso, 50% ridge
N_JOBS = 4                 # fits run in parallel on 4 CPU cores

samples = pd.read_csv(RES / "samples.csv", index_col="gsm")
panel = pd.read_csv(RES / "panel_scores.csv", index_col="gsm").loc[samples.index]
X_cpg = np.load(RES / "mvalues.npy", mmap_mode="r")
y = samples["y"].to_numpy()

COV_NUM = ["age"]
COV_CAT = ["phase", "batch", "euro"]
covs = samples[COV_NUM + COV_CAT].astype({"batch": str})


def covariate_encoder():
    """Impute + scale age; one-hot encode categorical covariates."""
    return ColumnTransformer([
        ("num", make_pipeline(SimpleImputer(strategy="median"), StandardScaler()), COV_NUM),
        ("cat", OneHotEncoder(drop="first", handle_unknown="ignore", sparse_output=False), COV_CAT),
    ])


def fit_predict_lr(Xtr, ytr, Xte):
    model = make_pipeline(StandardScaler(), LogisticRegression(max_iter=5000))
    model.fit(Xtr, ytr)
    return model.predict_proba(Xte)[:, 1]


def fit_predict_blackbox(cov_tr, cov_te, idx_tr, idx_te, ytr):
    # 1. choose the K most variable CpGs using the TRAINING samples only
    Xtr_all = np.asarray(X_cpg[idx_tr], dtype=np.float64)
    top = np.argsort(Xtr_all.var(axis=0))[-K_CPGS:]
    Xtr = np.hstack([cov_tr, Xtr_all[:, top]])
    Xte = np.hstack([cov_te, np.asarray(X_cpg[idx_te][:, top], dtype=np.float64)])
    del Xtr_all
    scaler = StandardScaler().fit(Xtr)
    Xtr, Xte = scaler.transform(Xtr), scaler.transform(Xte)

    # 2. pick the penalty strength by inner 3-fold CV on the training fold
    inner = list(StratifiedKFold(3, shuffle=True, random_state=SEED).split(Xtr, ytr))

    def inner_auc(alpha, itr, ite):
        m = elastic_net(alpha).fit(Xtr[itr], ytr[itr])
        return alpha, roc_auc_score(ytr[ite], m.predict_proba(Xtr[ite])[:, 1])

    results = Parallel(n_jobs=N_JOBS)(
        delayed(inner_auc)(a, itr, ite) for a in ALPHA_GRID for itr, ite in inner)
    mean_auc = pd.DataFrame(results, columns=["alpha", "auc"]).groupby("alpha")["auc"].mean()
    best_alpha = float(mean_auc.idxmax())

    # 3. refit on the whole training fold with the chosen penalty
    m = elastic_net(best_alpha).fit(Xtr, ytr)
    n_nonzero = int((m.coef_ != 0).sum())
    return m.predict_proba(Xte)[:, 1], best_alpha, n_nonzero


def elastic_net(alpha):
    return LogisticRegression(solver="saga", l1_ratio=L1_RATIO, alpha=alpha,
                              max_iter=2000, tol=1e-3)


def make_folds(scheme):
    if scheme == "leave_one_site_out":
        return [(np.where(samples.site != s)[0], np.where(samples.site == s)[0], s)
                for s in sorted(samples.site.unique())]
    # stratify on disease x site so every fold has the same mix
    strata = samples["y"].astype(str) + "_" + samples["site"]
    skf = StratifiedKFold(5, shuffle=True, random_state=SEED)
    return [(tr, te, f"fold{i+1}") for i, (tr, te) in enumerate(skf.split(samples, strata))]


records = []
for scheme in ["leave_one_site_out", "stratified_5fold"]:
    for tr, te, name in make_folds(scheme):
        t0 = time.time()
        enc = covariate_encoder().fit(covs.iloc[tr])
        cov_tr, cov_te = enc.transform(covs.iloc[tr]), enc.transform(covs.iloc[te])

        p_c = fit_predict_lr(cov_tr, y[tr], cov_te)
        p_a = fit_predict_lr(np.hstack([cov_tr, panel.iloc[tr]]), y[tr],
                             np.hstack([cov_te, panel.iloc[te]]))
        p_b, best_alpha, n_nz = fit_predict_blackbox(cov_tr, cov_te, tr, te, y[tr])

        records.append(pd.DataFrame({
            "gsm": samples.index[te], "scheme": scheme, "fold": name, "y": y[te],
            "site": samples.site.iloc[te].values, "phase": samples.phase.iloc[te].values,
            "p_covariates": p_c, "p_panel": p_a, "p_blackbox": p_b,
            "blackbox_alpha": best_alpha, "blackbox_nonzero": n_nz,
        }))
        print(f"{scheme:20s} {name:8s} test n={len(te):4d}  alpha={best_alpha}  "
              f"nonzero={n_nz:5d}  {time.time() - t0:5.0f}s", flush=True)

pd.concat(records).to_csv(RES / "oof_predictions.csv", index=False)
print("saved results/oof_predictions.csv")
