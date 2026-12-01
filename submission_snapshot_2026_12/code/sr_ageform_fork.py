# -*- coding: utf-8 -*-
"""A5: Age functional form fork — development-data-only comparison (linear vs 3-knot RCS).
Per admission_record rule this is a NEW analysis; the linear model remains the published
(frozen) specification. The comparison is confined to the NHANES development sample and
the NHIS external results are NOT used in any refit or selection.
Decision rule (declared before running this fork): retain the linear term unless the RCS
shows a material apparent-AUROC gain (> +0.010) together with a non-degraded
optimism-corrected calibration slope.
Output: analysis/output/sr_ageform_fork.json
"""
import os, json
for v in ["OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","NUMEXPR_NUM_THREADS"]:
    os.environ[v]="1"
import numpy as np, pandas as pd, statsmodels.api as sm

OUT = r"H:\眼科论文\题目4\analysis\output"
SEED = 20261028
NBOOT = 500
rng = np.random.default_rng(SEED)
KNOTS = np.array([55.0, 65.0, 75.0])   # knots pre-specified in the admission record

nh = pd.read_csv(os.path.join(OUT, "nhanes_derivation.csv"))
d = nh[nh["cc_pred"] == True].reset_index(drop=True)
assert len(d) == 5773 and d["amd_self"].sum() == 214
y = d["amd_self"].values.astype(float)

def rcs_basis(x, knots):
    K = len(knots)
    B = [np.ones_like(x), x]
    t_head, t_tail, t_next = knots[0], knots[-1], knots[-2]
    denom = (t_tail - t_head) ** 2
    for j in range(K - 2):
        tk = knots[j]
        u = np.clip(x - tk, 0, None) ** 3
        t1 = np.clip(x - t_tail, 0, None) ** 3 * (t_next - tk)
        t2 = np.clip(x - t_next, 0, None) ** 3 * (t_tail - tk)
        B.append((u - t1 + t2) / denom)
    return np.column_stack(B)

PREDS = ["age", "male", "smoke_former", "smoke_current", "obesity", "hypertension",
         "diabetes", "dyslipidemia"]
Xlin = np.asarray(sm.add_constant(d[PREDS].astype(float), has_constant="add"))
Bsp = rcs_basis(d["age"].values.astype(float), KNOTS)[:, 1:]   # drop constant col; keep age + 2 spline terms
Xspl = np.column_stack([np.ones(len(d)), d[["male","smoke_former","smoke_current","obesity",
                                            "hypertension","diabetes","dyslipidemia"]].astype(float).values, Bsp])

def auc_rank(y, p):
    ranks = pd.Series(p).rank(method="average").values
    n1 = y.sum(); n0 = len(y) - n1
    return (ranks[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)

m_lin = sm.GLM(y, Xlin, family=sm.families.Binomial()).fit()
m_spl = sm.GLM(y, Xspl, family=sm.families.Binomial()).fit()
p_lin = m_lin.predict(Xlin); p_spl = m_spl.predict(Xspl)
app_lin = auc_rank(y, p_lin); app_spl = auc_rank(y, p_spl)

# likelihood ratio test: 2 extra spline terms
lr = 2 * (m_spl.llf - m_lin.llf)
from scipy import stats
lrt_p = stats.chi2.sf(lr, 2)

def cal_slope(y, p):
    lp = np.log(np.clip(p, 1e-12, 1 - 1e-12) / (1 - np.clip(p, 1e-12, 1 - 1e-12)))
    X = sm.add_constant(lp, has_constant="add")
    return sm.GLM(y, X, family=sm.families.Binomial()).fit().params[1]

# bootstrap internal validation (Harrell): fit in resample, test in original sample
def optimism(fit_fn, predict_fn, nboot=NBOOT):
    apparent = auc_rank(y, predict_fn(fit_fn(y, None), None))
    opt = np.empty(nboot)
    sl_opt = np.empty(nboot)
    for b in range(nboot):
        ii = rng.choice(np.arange(len(y)), size=len(y), replace=True)
        yb = y[ii]
        beta = fit_fn(yb, ii)
        pb = predict_fn(beta, ii)          # apparent in resample
        po = predict_fn(beta, None)        # test in original
        opt[b] = auc_rank(yb, pb) - auc_rank(y, po)
        lp_o = np.log(np.clip(po, 1e-12, 1 - 1e-12) / (1 - np.clip(po, 1e-12, 1 - 1e-12)))
        Xo = sm.add_constant(lp_o, has_constant="add")
        sl_test = sm.GLM(y, Xo, family=sm.families.Binomial()).fit().params[1]
        lp_b = np.log(np.clip(pb, 1e-12, 1 - 1e-12) / (1 - np.clip(pb, 1e-12, 1 - 1e-12)))
        Xb = sm.add_constant(lp_b, has_constant="add")
        sl_boot = sm.GLM(yb, Xb, family=sm.families.Binomial()).fit().params[1]
        # guard against IRLS divergence under quasi-separation in some resamples
        sl_opt[b] = sl_boot - sl_test if np.isfinite(sl_boot) and abs(sl_boot) < 50 else np.nan
    n_div = int(np.isnan(sl_opt).sum())
    return apparent - opt.mean(), cal_slope(y, predict_fn(fit_fn(y, None), None)) - np.nanmedian(sl_opt), n_div

fit_lin = lambda yb, ii: sm.GLM(yb, Xlin if ii is None else Xlin[ii],
                                family=sm.families.Binomial()).fit().params
pred_lin = lambda beta, ii: Xlin @ beta if ii is None else Xlin[ii] @ beta
fit_spl = lambda yb, ii: sm.GLM(yb, Xspl if ii is None else Xspl[ii],
                                family=sm.families.Binomial()).fit().params
pred_spl = lambda beta, ii: Xspl @ beta if ii is None else Xspl[ii] @ beta

iv_lin_auc, iv_lin_sl, div_lin = optimism(fit_lin, pred_lin)
iv_spl_auc, iv_spl_sl, div_spl = optimism(fit_spl, pred_spl)

out = dict(
    gate=dict(n=len(d), events=int(y.sum()), apparent_auroc_linear=float(app_lin),
              coefficients_linear={k: float(v) for k, v in
                  zip(["const"] + PREDS, m_lin.params)}),
    knots=KNOTS.tolist(), nboot=NBOOT, seed=SEED,
    development_only_comparison=dict(
        apparent_auroc=dict(linear=float(app_lin), rcs=float(app_spl),
                            delta=float(app_spl - app_lin)),
        optimism_corrected_auroc=dict(linear=float(iv_lin_auc), rcs=float(iv_spl_auc),
                                      delta=float(iv_spl_auc - iv_lin_auc)),
        optimism_corrected_calibration_slope=dict(
            linear=float(iv_lin_sl), rcs=float(iv_spl_sl),
            note="NOT used in the decision: internal slope optimism is unstable at 214 events "
                 "(divergent bootstrap slope fits: linear %d/%d, rcs %d/%d), consistent with "
                 "internal_validation.json where slope optimism was intentionally not reported."
                 % (div_lin, NBOOT, div_spl, NBOOT)),
        lrt_2df=dict(lr_stat=float(lr), p=float(lrt_p))),
    decision_rule="retain linear unless RCS gains >+0.010 apparent AUROC AND slope does not degrade",
    decision_applied="LINEAR retained" if not (app_spl - app_lin > 0.010) else "see delta",
    disclosure="Development-sample-only comparison; the external (NHIS) results were seen before "
               "this fork ran and were NOT used in any refit; the published frozen model remains linear.")
with open(os.path.join(OUT, "sr_ageform_fork.json"), "w") as f:
    json.dump(out, f, indent=2)
print(json.dumps({k: v for k, v in out.items() if k != "gate"}, indent=1))
print("apparent linear", round(app_lin, 4), "rcs", round(app_spl, 4))
print("DONE -> sr_ageform_fork.json")
