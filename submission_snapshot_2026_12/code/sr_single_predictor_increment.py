import os
for v in ["OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"]:
    os.environ[v] = "1"

import json
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.api as sm

OUT = Path(r"H:\眼科论文\题目4\analysis\output")
SEED = 20261028
NBOOT = 1000
nh = pd.read_csv(OUT / "nhanes_derivation.csv")
dev = nh[nh["cc_pred"] == True].reset_index(drop=True)
ext_all = pd.read_csv(OUT / "nhis_external.csv")
ext = ext_all[ext_all["cc_pred"] == True].reset_index(drop=True)
assert len(dev) == 5773 and dev["amd_self"].sum() == 214
assert len(ext) == 38683 and ext["amd_self"].sum() == 1392

MODELS = {
    "smoking": ["smoke_former", "smoke_current"],
    "obesity": ["obesity"],
    "hypertension": ["hypertension"],
    "diabetes": ["diabetes"],
    "high_cholesterol": ["dyslipidemia"],
}


def auc_rank(y, p, w=None):
    if w is None:
        ranks = pd.Series(p).rank(method="average").to_numpy()
        n1 = y.sum()
        n0 = len(y) - n1
        return (ranks[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)
    o = np.argsort(p, kind="mergesort")
    y, p, w = y[o], p[o], w[o]
    ends = np.r_[np.flatnonzero(np.diff(p)) + 1, len(p)]
    neg = np.cumsum(w * (y == 0))[ends - 1]
    pos = np.cumsum(w * (y == 1))[ends - 1]
    neg0, pos0 = np.r_[0, neg[:-1]], np.r_[0, pos[:-1]]
    return np.sum((pos - pos0) * (neg0 + 0.5 * (neg - neg0))) / (pos[-1] * neg[-1])


def fit_model(predictors):
    X = sm.add_constant(dev[["age"] + predictors].astype(float), has_constant="add")
    return sm.GLM(dev["amd_self"].astype(float), X, family=sm.families.Binomial()).fit()


def predict(model, predictors, frame):
    X = sm.add_constant(frame[["age"] + predictors].astype(float), has_constant="add")
    return np.asarray(model.predict(X))


def calibration(y, lp):
    X = sm.add_constant(lp, has_constant="add")
    slope_fit = sm.GLM(y, X, family=sm.families.Binomial()).fit()
    citl_fit = sm.GLM(y, np.ones((len(y), 1)), offset=lp, family=sm.families.Binomial()).fit()
    return float(slope_fit.params[1]), float(slope_fit.conf_int()[1, 0]), float(slope_fit.conf_int()[1, 1]), float(citl_fit.params[0]), float(citl_fit.conf_int()[0, 0]), float(citl_fit.conf_int()[0, 1])


age_fit = fit_model([])
p_age = predict(age_fit, [], ext)
y = ext["amd_self"].to_numpy(dtype=float)
w = ext["weight"].to_numpy(dtype=float) / 2
lp_age = np.log(p_age / (1 - p_age))
age_cal = calibration(y, lp_age)
results = {
    "seed": SEED,
    "nboot": NBOOT,
    "models": {
        "age_only": {
            "derivation_auroc": float(auc_rank(dev["amd_self"].to_numpy(dtype=float), predict(age_fit, [], dev))),
            "external_unweighted_auroc": float(auc_rank(y, p_age)),
            "external_weighted_auroc": float(auc_rank(y, p_age, w)),
            "external_unweighted_calibration": age_cal,
        }
    },
}
predictions = {"age_only": p_age}
for name, predictors in MODELS.items():
    fit = fit_model(predictors)
    p = predict(fit, predictors, ext)
    predictions[name] = p
    lp = np.log(p / (1 - p))
    results["models"][name] = {
        "predictors_added_to_age": predictors,
        "coefficients": {term: float(value) for term, value in zip(fit.params.index, fit.params)},
        "derivation_auroc": float(auc_rank(dev["amd_self"].to_numpy(dtype=float), predict(fit, predictors, dev))),
        "external_unweighted_auroc": float(auc_rank(y, p)),
        "external_weighted_auroc": float(auc_rank(y, p, w)),
        "external_unweighted_calibration": calibration(y, lp),
    }

rng = np.random.default_rng(SEED)
deltas = {name: {"auroc": [], "brier": [], "auroc_w": [], "brier_w": []} for name in MODELS}
for _ in range(NBOOT):
    ii = rng.integers(0, len(ext), len(ext))
    yy, ww, pa = y[ii], w[ii], p_age[ii]
    if len(np.unique(yy)) < 2:
        continue
    for name in MODELS:
        pp = predictions[name][ii]
        deltas[name]["auroc"].append(auc_rank(yy, pp) - auc_rank(yy, pa))
        deltas[name]["brier"].append(np.mean((yy - pp) ** 2) - np.mean((yy - pa) ** 2))
        deltas[name]["auroc_w"].append(auc_rank(yy, pp, ww) - auc_rank(yy, pa, ww))
        deltas[name]["brier_w"].append(np.average((yy - pp) ** 2, weights=ww) - np.average((yy - pa) ** 2, weights=ww))

results["paired_increment_vs_age_only"] = {}
for name in MODELS:
    pp = predictions[name]
    points = {
        "auroc": auc_rank(y, pp) - auc_rank(y, p_age),
        "brier": np.mean((y - pp) ** 2) - np.mean((y - p_age) ** 2),
        "auroc_w": auc_rank(y, pp, w) - auc_rank(y, p_age, w),
        "brier_w": np.average((y - pp) ** 2, weights=w) - np.average((y - p_age) ** 2, weights=w),
    }
    results["paired_increment_vs_age_only"][name] = {
        key: {"point": float(points[key]), "ci95": [float(v) for v in np.quantile(deltas[name][key], [0.025, 0.975])]}
        for key in points
    }

results["notes"] = [
    "Exploratory one-predictor-at-a-time models, each derived in the same NHANES complete cases and applied unchanged to NHIS.",
    "Smoking enters jointly as former/current indicators. Positive delta Brier means worse prediction error than age alone.",
    "Unweighted and weighted comparisons use identical resamples. Weighted intervals are bootstrap uncertainty for the weighted estimand, not complex-survey design intervals.",
    "These analyses describe external predictive contribution and are not independent validation cohorts or multiplicity-adjusted significance tests.",
]
(OUT / "sr_single_predictor_increment.json").write_text(json.dumps(results, indent=2), encoding="utf-8")
print(json.dumps(results["paired_increment_vs_age_only"], indent=2))
print("DONE -> sr_single_predictor_increment.json")
