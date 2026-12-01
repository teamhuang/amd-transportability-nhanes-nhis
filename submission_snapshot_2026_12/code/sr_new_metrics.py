# -*- coding: utf-8 -*-
"""A4: Full performance-metric set for the frozen model on NHIS, both estimands.
Adds ICI (spline calibration-curve based), scaled Brier, E/O ratio, and
sensitivity/specificity/PPV/NPV at the analysed thresholds (2/5/8/10%), unweighted and
design-weighted. Gate: primary metrics must reproduce published values.
Output: analysis/output/sr_new_metrics.json
"""
import os, json
for v in ["OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","NUMEXPR_NUM_THREADS"]:
    os.environ[v]="1"
import numpy as np, pandas as pd, statsmodels.api as sm

OUT = r"H:\眼科论文\题目4\analysis\output"
ORIG = dict(const=-9.631670654242646, age=0.09447397035972187, male=-0.46566838200751537,
            smoke_former=0.3070134783615888, smoke_current=0.11785379506291842,
            obesity=0.16683794731138601, hypertension=-0.018509105840900424,
            diabetes=0.08900638922680451, dyslipidemia=0.2686274594590648)
PREDS = ["age", "male", "smoke_former", "smoke_current", "obesity", "hypertension",
         "diabetes", "dyslipidemia"]
THRESHOLDS = [0.02, 0.05, 0.08, 0.10]

nhis = pd.read_csv(os.path.join(OUT, "nhis_external.csv"))
nhis = nhis[nhis["cc_pred"] == True].reset_index(drop=True)
assert len(nhis) == 38683 and nhis["amd_self"].sum() == 1392

lp = ORIG["const"] + sum(ORIG[k] * nhis[k] for k in PREDS)
p = 1 / (1 + np.exp(-lp))
y = nhis["amd_self"].values.astype(float)
w = nhis["weight"].values / 2.0   # pooled 2016+2017 per NCHS guidance

# gate
o = np.argsort(p); yy = y[o]; pp = p[o]
n1 = yy.sum(); n0 = len(yy) - n1
ranks = pd.Series(pp).rank(method="average").values
auc_uw = (ranks[yy == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)
assert abs(auc_uw - 0.7737) < 5e-4, auc_uw
X = sm.add_constant(lp, has_constant="add")
slope_uw = sm.GLM(y, X, family=sm.families.Binomial()).fit().params.iloc[1]
assert abs(slope_uw - 0.8723) < 1e-3, slope_uw

def wquantile(x, w, qs):
    o = np.argsort(x, kind="mergesort")
    x = x[o]; w = w[o]
    cw = np.cumsum(w) / w.sum()
    return np.interp(qs, cw, x)

def ici_spline(y, p, wts=None, k=4):
    """ICI: mean |p - calibrated(p)|; calibration curve via k-knot RCS on logit(p),
    fitted with (optional survey) weights; knots at (weighted) quantiles of logit(p)."""
    lp = np.log(p / (1 - p))
    qs = np.linspace(0.05, 0.95, k)
    if wts is not None:
        knots = wquantile(lp, wts, qs)
    else:
        knots = np.quantile(lp, qs)
    def rcs_basis(x, knots):
        K = len(knots)
        B = [np.ones_like(x), x]
        kn = knots
        t_tail = kn[-1]; t_head = kn[0]
        denom = (t_tail - t_head) ** 2
        for j in range(K - 2):
            tk = kn[j]
            def _f(x, tk=tk):
                u = np.clip(x - tk, 0, None) ** 3
                t1 = np.clip(x - t_tail, 0, None) ** 3 * (kn[-2] - tk)
                t2 = np.clip(x - kn[-2], 0, None) ** 3 * (t_tail - tk)
                return (u - t1 + t2) / denom
            B.append(_f(x))
        return np.column_stack(B)
    B = rcs_basis(lp, knots)
    if wts is not None:
        m = sm.WLS(y, B, weights=wts).fit()
    else:
        m = sm.OLS(y, B).fit()
    cal = m.predict(B)
    ici = np.mean((np.abs(p - cal)) * (wts / wts.mean() if wts is not None else 1.0))
    eci_abs = ici  # same definition
    return dict(ICI=float(ici), calibration_intercept_obs_minus_pred=float(np.mean((y - p) * (wts / wts.mean() if wts is not None else 1.0))))

def metrics_all(y, p, w=None, tag=""):
    if w is None:
        w = np.ones_like(y)
    B = float(np.average((y - p) ** 2, weights=w))
    prev = float(np.average(y, weights=w))
    bnull = prev * (1 - prev)
    eo = float(np.average(y, weights=w) / np.average(p, weights=w))
    ici = ici_spline(y, p, w)
    th = []
    for t in THRESHOLDS:
        flag = p >= t
        tp = float(np.average(flag & (y == 1), weights=w))
        fp = float(np.average(flag & (y == 0), weights=w))
        fn = float(np.average(~flag & (y == 1), weights=w))
        tn = float(np.average(~flag & (y == 0), weights=w))
        th.append(dict(threshold=t, sensitivity=tp / (tp + fn), specificity=tn / (tn + fp),
                       ppv=tp / (tp + fp), npv=tn / (tn + fn),
                       flagged_rate=float(np.average(flag, weights=w)),
                       nb_model=float(np.average(flag & (y == 1), weights=w) - t / (1 - t) * np.average(flag & (y == 0), weights=w)),
                       nb_all=float(np.average(y == 1, weights=w) - t / (1 - t) * 1.0),
                       nb_none=0.0))
    return dict(tag=tag, auroc_unweighted_only=None if w is not None else None,
                brier=B, brier_null=bnull, scaled_brier=1 - B / bnull,
                e_o_ratio=eo, observed=prev, mean_pred=float(np.average(p, weights=w)),
                ICI=ici["ICI"], obs_minus_pred_mean=ici["calibration_intercept_obs_minus_pred"],
                thresholds=th)

out = dict(
    unweighted_primary=metrics_all(y, p, None, "NHIS pooled unweighted analytic sample"),
    design_weighted=metrics_all(y, p, w, "NHIS pooled design-weighted (WTFA_SA/2)"),
    thresholds=list(THRESHOLDS),
    note="ICI from 4-knot restricted-cubic-spline calibration curve on logit(p); "
         "weighted ICI uses WLS with survey weights; E/O = weighted observed / weighted predicted.")
with open(os.path.join(OUT, "sr_new_metrics.json"), "w") as f:
    json.dump(out, f, indent=2)
for tag in ("unweighted_primary", "design_weighted"):
    m = out[tag]
    print(tag, "Brier", round(m["brier"], 5), "scaledBrier", round(m["scaled_brier"], 4),
          "E/O", round(m["e_o_ratio"], 4), "ICI", round(m["ICI"], 5))
    for t in m["thresholds"]:
        print("   t=%.2f sens %.3f spec %.3f ppv %.3f npv %.3f flagged %.3f" %
              (t["threshold"], t["sensitivity"], t["specificity"], t["ppv"], t["npv"], t["flagged_rate"]))
print("DONE -> sr_new_metrics.json")
