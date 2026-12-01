# -*- coding: utf-8 -*-
"""Four nested models x full metric set on NHIS, both estimands, with paired bootstrap.
Models: age-only, age+sex, mode-clean (age+sex+smoking+diabetes), full (7).
Refit in NHANES complete cases (unweighted, frozen convention); transport unchanged.
Gates: external AUROC/slope/CITL must reproduce published Table 1 for all four models.
Output: analysis/output/sr_nested_full_metrics.json
"""
import os, json
for v in ["OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","NUMEXPR_NUM_THREADS"]:
    os.environ[v]="1"
import numpy as np, pandas as pd, statsmodels.api as sm

OUT = r"H:\眼科论文\题目4\analysis\output"
SEED = 20261028; NBOOT = 1000
rng = np.random.default_rng(SEED)
THRESH = [0.02, 0.05, 0.08, 0.10]

nh = pd.read_csv(os.path.join(OUT, "nhanes_derivation.csv"))
d = nh[nh["cc_pred"] == True].reset_index(drop=True)
assert len(d) == 5773 and d["amd_self"].sum() == 214
nhis = pd.read_csv(os.path.join(OUT, "nhis_external.csv"))
nhis = nhis[nhis["cc_pred"] == True].reset_index(drop=True)
assert len(nhis) == 38683 and nhis["amd_self"].sum() == 1392

MODELS = {
    "age_only":   ["age"],
    "age_sex":    ["age", "male"],
    "mode_clean": ["age", "male", "smoke_former", "smoke_current", "diabetes"],
    "full":       ["age", "male", "smoke_former", "smoke_current", "obesity",
                   "hypertension", "diabetes", "dyslipidemia"],
}
GATES = {  # published Table 1 external values
    "age_only":   dict(auc=0.7701, slope=0.94,    citl=-0.1672),
    "age_sex":    dict(auc=0.7695, slope=0.903,   citl=-0.2048),
    "mode_clean": dict(auc=0.7716, slope=0.8947,  citl=-0.1998),
    "full":       dict(auc=0.7737, slope=0.8723,  citl=-0.2131),
}

def auc_rank(y, p, w=None):
    if w is None:
        ranks = pd.Series(p).rank(method="average").values
        n1 = y.sum(); n0 = len(y) - n1
        return (ranks[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)
    o = np.argsort(p, kind="mergesort")
    y, p, w = y[o], p[o], w[o]
    ends = np.r_[np.flatnonzero(np.diff(p)) + 1, len(p)]
    neg = np.cumsum(w * (y == 0))[ends - 1]
    pos = np.cumsum(w * (y == 1))[ends - 1]
    neg0, pos0 = np.r_[0, neg[:-1]], np.r_[0, pos[:-1]]
    return np.sum((pos - pos0) * (neg0 + 0.5 * (neg - neg0))) / (pos[-1] * neg[-1])

def wquantile(x, w, qs):
    o = np.argsort(x, kind="mergesort"); x = x[o]; w = w[o]
    return np.interp(qs, np.cumsum(w) / w.sum(), x)

def ici_spline(y, p, wts=None):
    lp = np.log(np.clip(p, 1e-12, 1 - 1e-12) / (1 - np.clip(p, 1e-12, 1 - 1e-12)))
    knots = wquantile(lp, wts, np.linspace(0.05, 0.95, 4)) if wts is not None else np.quantile(lp, np.linspace(0.05, 0.95, 4))
    kn = knots; th, tl, tn = kn[0], kn[-1], kn[-2]
    den = (tl - th) ** 2
    cols = [np.ones_like(lp), lp]
    for tk in kn[:-2]:
        u = np.clip(lp - tk, 0, None) ** 3
        t1 = np.clip(lp - tl, 0, None) ** 3 * (tn - tk)
        t2 = np.clip(lp - tn, 0, None) ** 3 * (tl - tk)
        cols.append((u - t1 + t2) / den)
    B = np.column_stack(cols)
    W = np.ones_like(y) if wts is None else wts / wts.mean()
    cal = sm.WLS(y, B, weights=W).fit().predict(B)
    ici = float(np.mean(np.abs(p - cal) * W))
    return ici

def full_metrics(y, p, w=None):
    if w is None:
        w = np.ones_like(y, dtype=float)
    B = float(np.average((y - p) ** 2, weights=w))
    prev = float(np.average(y, weights=w))
    X = np.asarray(sm.add_constant(np.log(p / (1 - p)), has_constant="add"))
    slope = sm.GLM(y, X, family=sm.families.Binomial(),
                   freq_weights=None if w is None else w).fit().params[1]
    citl = sm.GLM(y, np.ones((len(y), 1)), offset=np.log(p / (1 - p)),
                  family=sm.families.Binomial(),
                  freq_weights=None if w is None else w).fit().params[0]
    eo = float(prev / np.average(p, weights=w))
    nb = {}
    for t in THRESH:
        flag = (p >= t).astype(float)
        nb[t] = float(np.average(flag * (y == 1), weights=w) - t / (1 - t) * np.average(flag * (y == 0), weights=w))
    return dict(auroc=float(auc_rank(y, p, w)), slope=float(slope), citl=float(citl),
                brier=B, brier_null=float(prev * (1 - prev)), scaled_brier=1 - B / (prev * (1 - prev)),
                e_o=eo, mean_pred=float(np.average(p, weights=w)), observed=prev, ici=ici_spline(y, p, w),
                net_benefit=nb)

y = d["amd_self"].values.astype(float)
ye = nhis["amd_self"].values.astype(float)
we = nhis["weight"].values / 2.0

results = {}
fits = {}
for name, preds in MODELS.items():
    X = np.asarray(sm.add_constant(d[preds].astype(float), has_constant="add"))
    m = sm.GLM(y, X, family=sm.families.Binomial()).fit()
    fits[name] = dict(beta=np.asarray(m.params), preds=preds)
    p_dev = m.predict(X)
    lp_ext = m.params[0] + nhis[preds].astype(float).values @ m.params[1:]
    p_ext = 1 / (1 + np.exp(-lp_ext))
    g = GATES[name]
    met_uw = full_metrics(ye, p_ext, None)
    met_w  = full_metrics(ye, p_ext, we)
    # gates (unweighted; freq-weighted GLM slope matches published weighted convention)
    assert abs(met_uw["auroc"] - g["auc"]) < 5e-4, (name, met_uw["auroc"], g["auc"])
    assert abs(met_uw["slope"] - g["slope"]) < 1e-3, (name, met_uw["slope"], g["slope"])
    assert abs(met_uw["citl"] - g["citl"]) < 1e-3, (name, met_uw["citl"], g["citl"])
    results[name] = dict(
        derivation_auroc=float(auc_rank(y, p_dev)),
        unweighted=met_uw, weighted=met_w,
        coefficients={k: float(v) for k, v in zip(['const'] + preds, m.params)})
    print(f"{name}: dev {results[name]['derivation_auroc']:.4f} | ext uw {met_uw['auroc']:.4f} "
          f"slope {met_uw['slope']:.4f} ici {met_uw['ici']:.5f} | w {met_w['auroc']:.4f} "
          f"slope {met_w['slope']:.4f} ici {met_w['ici']:.5f} | gates OK")

# CANONICAL paired-bootstrap run: identical resamples across all four models AND both
# estimands. S12 / S25 / main text all draw from this single frozen run (seed 20261028).
idx0 = np.arange(len(ye))
lp_by_model = {n: f["beta"][0] + nhis[f["preds"]].astype(float).values @ f["beta"][1:]
               for n, f in fits.items()}
p_by_model = {n: 1 / (1 + np.exp(-v)) for n, v in lp_by_model.items()}

def nb_at(p, y, w, t=0.05):
    flag = (p >= t).astype(float)
    return np.average(flag * (y == 1), weights=w) - t / (1 - t) * np.average(flag * (y == 0), weights=w)

deltas = {n: {k: np.empty(NBOOT) for k in
              ("auroc", "brier", "nb5", "auroc_w", "brier_w", "nb5_w")}
          for n in MODELS if n != "age_only"}
for b in range(NBOOT):
    ii = rng.choice(idx0, size=len(ye), replace=True)
    yb = ye[ii]; wb = we[ii]
    for n in deltas:
        pf = p_by_model[n][ii]; pa = p_by_model["age_only"][ii]
        deltas[n]["auroc"][b] = auc_rank(yb, pf) - auc_rank(yb, pa)
        deltas[n]["brier"][b] = np.mean((yb - pf) ** 2) - np.mean((yb - pa) ** 2)
        deltas[n]["nb5"][b] = nb_at(pf, yb, np.ones_like(wb)) - nb_at(pa, yb, np.ones_like(wb))
        deltas[n]["auroc_w"][b] = auc_rank(yb, pf, wb) - auc_rank(yb, pa, wb)
        deltas[n]["brier_w"][b] = np.average((yb - pf) ** 2, weights=wb) - np.average((yb - pa) ** 2, weights=wb)
        deltas[n]["nb5_w"][b] = nb_at(pf, yb, wb) - nb_at(pa, yb, wb)
paired = {}
for n in deltas:
    pf0 = p_by_model[n]; pa0 = p_by_model["age_only"]
    pts = dict(
        auroc=auc_rank(ye, pf0) - auc_rank(ye, pa0),
        brier=np.mean((ye - pf0) ** 2) - np.mean((ye - pa0) ** 2),
        nb5=nb_at(pf0, ye, np.ones_like(we)) - nb_at(pa0, ye, np.ones_like(we)),
        auroc_w=auc_rank(ye, pf0, we) - auc_rank(ye, pa0, we),
        brier_w=np.average((ye - pf0) ** 2, weights=we) - np.average((ye - pa0) ** 2, weights=we),
        nb5_w=nb_at(pf0, ye, we) - nb_at(pa0, ye, we))
    paired[n] = {k: dict(point=float(pts[k]),
                         ci=[float(np.quantile(deltas[n][k], 0.025)), float(np.quantile(deltas[n][k], 0.975))])
                 for k in pts}

out = dict(seed=SEED, nboot=NBOOT, models=results, paired_vs_age_only=paired,
           gate="all four models reproduce published Table 1 external AUROC/slope/CITL",
           note="CANONICAL single frozen run for ALL paired deltas (S12, S25, main text); unweighted "
                "and design-weighted estimands from identical resamples. Weighted point metrics use "
                "freq-weight GLM (same convention as published S10); formal svydesign-based inference "
                "for the full model is in sr_svy_design.json. The earlier separate-run values "
                "(sr_increment_robust.py) are retained in the deposit.")
with open(os.path.join(OUT, "sr_nested_full_metrics.json"), "w") as f:
    json.dump(out, f, indent=2)
print("DONE -> sr_nested_full_metrics.json")
