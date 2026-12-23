"""
Step 5 - Evaluate the out-of-fold predictions.

For each CV scheme:
  * AUC of each model on the pooled out-of-fold predictions,
    with a 95% bootstrap confidence interval (2000 resamples of samples)
  * DeLong test for paired AUC differences: panel vs black box,
    panel vs covariates, black box vs covariates
    (DeLong, DeLong & Clarke-Pearson 1988, Biometrics 44:837-845, PMID 3203132)
  * AUC within each held-out site (leave-one-site-out only)
  * AUC within cycle-phase groups with enough samples (PE and MSE)
  * ROC curve figure

Outputs: results/auc_summary.csv, results/delong_tests.csv,
         results/auc_by_site.csv, results/auc_by_phase.csv,
         results/roc_<scheme>.png
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import norm
from sklearn.metrics import roc_auc_score, roc_curve

RES = Path("results")
MODELS = {"p_covariates": "C: covariates only",
          "p_panel": "A: 8-gene panel + covariates",
          "p_blackbox": "B: black box + covariates"}
N_BOOT = 2000
rng = np.random.default_rng(2026)


def bootstrap_ci(y, p, n=N_BOOT):
    aucs = []
    for _ in range(n):
        i = rng.integers(0, len(y), len(y))
        if y[i].min() == y[i].max():
            continue  # a resample with only one class has no AUC
        aucs.append(roc_auc_score(y[i], p[i]))
    return np.percentile(aucs, [2.5, 97.5])


def delong_components(y, p):
    """Per-sample 'placement values' used by the DeLong method."""
    pos, neg = p[y == 1], p[y == 0]
    # psi(x, z) = 1 if x > z, 0.5 if tied, 0 otherwise
    cmp = (pos[:, None] > neg[None, :]) + 0.5 * (pos[:, None] == neg[None, :])
    return cmp.mean(axis=1), cmp.mean(axis=0), cmp.mean()   # V10, V01, AUC


def delong_test(y, p1, p2):
    v10_1, v01_1, auc1 = delong_components(y, p1)
    v10_2, v01_2, auc2 = delong_components(y, p2)
    s10 = np.cov(np.vstack([v10_1, v10_2]))
    s01 = np.cov(np.vstack([v01_1, v01_2]))
    m, n = len(v10_1), len(v01_1)
    s = s10 / m + s01 / n
    var = s[0, 0] + s[1, 1] - 2 * s[0, 1]
    z = (auc1 - auc2) / np.sqrt(var)
    return auc1 - auc2, z, 2 * norm.sf(abs(z))


oof = pd.read_csv(RES / "oof_predictions.csv")
summary, tests, by_site, by_phase = [], [], [], []

for scheme, d in oof.groupby("scheme"):
    y = d["y"].to_numpy()
    fig, ax = plt.subplots(figsize=(5, 5))
    for col, label in MODELS.items():
        p = d[col].to_numpy()
        auc = roc_auc_score(y, p)
        lo, hi = bootstrap_ci(y, p)
        summary.append({"scheme": scheme, "model": label, "auc": auc,
                        "ci_low": lo, "ci_high": hi, "n": len(y)})
        fpr, tpr, _ = roc_curve(y, p)
        ax.plot(fpr, tpr, label=f"{label} (AUC {auc:.2f})")
    ax.plot([0, 1], [0, 1], "--", color="grey", lw=1)
    ax.set_xlabel("False positive rate (1 - specificity)")
    ax.set_ylabel("True positive rate (sensitivity)")
    ax.set_title(f"Out-of-fold ROC: {scheme.replace('_', ' ')}")
    ax.legend(fontsize=8, loc="lower right")
    fig.tight_layout()
    fig.savefig(RES / f"roc_{scheme}.png", dpi=150)
    plt.close(fig)

    for a, b in [("p_panel", "p_blackbox"), ("p_panel", "p_covariates"),
                 ("p_blackbox", "p_covariates")]:
        diff, z, pval = delong_test(y, d[a].to_numpy(), d[b].to_numpy())
        tests.append({"scheme": scheme, "comparison": f"{MODELS[a]} vs {MODELS[b]}",
                      "auc_difference": diff, "z": z, "p_value": pval})

    groups = [("site", by_site)] if scheme == "leave_one_site_out" else []
    groups.append(("phase", by_phase))
    for var, store in groups:
        for level, g in d.groupby(var):
            if g["y"].nunique() < 2 or (g["y"] == 0).sum() < 20:
                continue  # too few controls for a stable AUC
            row = {"scheme": scheme, var: level, "n": len(g),
                   "n_controls": int((g["y"] == 0).sum())}
            for col, label in MODELS.items():
                row[label] = roc_auc_score(g["y"], g[col])
            store.append(row)

for name, rows in [("auc_summary", summary), ("delong_tests", tests),
                   ("auc_by_site", by_site), ("auc_by_phase", by_phase)]:
    df = pd.DataFrame(rows)
    df.to_csv(RES / f"{name}.csv", index=False)
    print(f"\n=== {name} ===")
    print(df.round(3).to_string(index=False))
