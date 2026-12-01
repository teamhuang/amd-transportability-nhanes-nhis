# -*- coding: utf-8 -*-
"""A3: Lipid-definition fork (new analysis; original multi-analyte definition retained).
Fork definitions:
  (A) TC/HDL-only dyslipidemia (full examined sample; no fasting dependence):
      TC>=240 or HDL<40 (male) / <50 (female).
  (B) Original multi-analyte definition, weighted derivation restricted to the overnight-
      fasting subsample using WTSAF2YR/2 (per-weight-class correct weight).
  (C) TC/HDL-only definition, weighted derivation with WTMEC2YR/2 (full sample).
Frozen-form logistic refit in NHANES under each definition -> transport unchanged NHIS
(ever-told CHLEV) -> AUROC/slope/CITL/Brier + paired dAUROC vs age-only (1,000-replicate
bootstrap, seed 20261028, one frozen run).
Output: analysis/output/sr_lipid_fork.json
"""
import os, json
for v in ["OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","NUMEXPR_NUM_THREADS"]:
    os.environ[v]="1"
import numpy as np, pandas as pd, statsmodels.api as sm

OUT = r"H:\眼科论文\题目4\analysis\output"
SEED = 20261028
NBOOT = 1000
rng = np.random.default_rng(SEED)

nh = pd.read_csv(os.path.join(OUT, "nhanes_derivation.csv"))
nhis = pd.read_csv(os.path.join(OUT, "nhis_external.csv"))
nhis = nhis[nhis["cc_pred"] == True].reset_index(drop=True)
assert len(nhis) == 38683 and nhis["amd_self"].sum() == 1392

# fasting subsample weight WTSAF2YR ships with the TRIGLY file (D=2005-06, E=2007-08)
fx = []
for suf in ("D", "E"):
    f = rf"H:\眼科论文\题目4\data\raw\nhanes\TRIGLY_{suf}.xpt"
    t = pd.read_sas(f)[["SEQN", "WTSAF2YR"]]
    t["cycle"] = suf
    fx.append(t)
fx = pd.concat(fx).drop_duplicates("SEQN")
nh = nh.merge(fx[["SEQN", "WTSAF2YR"]], on="SEQN", how="left")
nh["WTSAF2YR"] = nh["WTSAF2YR"].astype(float)

def tc_hdl_def(df):
    sex = df["RIAGENDR"] if "RIAGENDR" in df.columns else (2 - df["male"])  # male(1/0)->RIAGENDR(1/2)
    hi_tc = df["LBXTC"] >= 240
    lo_hdl = ((sex == 1) & (df["LBDHDD"] < 40)) | ((sex == 2) & (df["LBDHDD"] < 50))
    dys = hi_tc | lo_hdl
    has = df[["LBXTC", "LBDHDD"]].notna().all(axis=1)
    return np.where(has, dys.fillna(False).astype(float), np.nan)

PREDS = ["age", "male", "smoke_former", "smoke_current", "obesity", "hypertension",
         "diabetes", "dyslipidemia"]

def fit_and_gate(df, label, gate_apparent=None):
    d = df.copy()
    ok = d["cc_pred"] & d["dyslipidemia"].notna()
    d = d[ok].reset_index(drop=True)
    X = sm.add_constant(d[PREDS].astype(float), has_constant="add")
    m = sm.GLM(d["amd_self"].astype(float), X, family=sm.families.Binomial()).fit()
    p = m.predict(X)
    apparent = auc(d["amd_self"].astype(float).values, p.values)
    lp_ext = logit_np(nhis[PREDS].astype(float).values, m.params.values)
    pred_ext = 1 / (1 + np.exp(-lp_ext))
    met = metrics(nhis["amd_self"].values, pred_ext)
    # age-only counterpart on the SAME sample
    Xa = sm.add_constant(d[["age"]].astype(float), has_constant="add")
    ma = sm.GLM(d["amd_self"].astype(float), Xa, family=sm.families.Binomial()).fit()
    lp_ext_a = logit_np(nhis[["age"]].astype(float).values, ma.params.values)
    met_a = metrics(nhis["amd_self"].values, 1 / (1 + np.exp(-lp_ext_a)))
    res = dict(label=label, n=int(len(d)), events=int(d["amd_self"].sum()),
               coefficients={k: float(v) for k, v in m.params.items()},
               apparent_auroc=float(apparent),
               external=met, external_age_only=met_a,
               ext_prev_pred=float(pred_ext.mean()), ext_prev_obs=float(nhis["amd_self"].mean()))
    if gate_apparent is not None:
        assert abs(apparent - gate_apparent) < 1e-6, (apparent, gate_apparent)
    return res, (m, ma, d)

def logit_np(X, coefs):
    return coefs[0] + X @ coefs[1:]

def auc(y, p):
    o = np.argsort(p, kind="mergesort")
    y = np.asarray(y)[o]; p = np.asarray(p)[o]
    # weighted Mann-Whitney with midrank tie handling (unweighted here)
    ranks = np.arange(1, len(p) + 1, dtype=float)
    # average ranks for ties
    import scipy.stats as st
    ranks = st.rankdata(p)
    n1 = y.sum()
    n0 = len(y) - n1
    return (ranks[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)

def metrics(y, p):
    a = auc(y, p)
    lp = np.log(p / (1 - p))
    X = sm.add_constant(lp, has_constant="add")
    sl = sm.GLM(y, X, family=sm.families.Binomial()).fit().params[1]
    citl = sm.GLM(y, np.ones((len(y), 1)), offset=lp,
                  family=sm.families.Binomial()).fit().params[0]
    brier = float(np.mean((y - p) ** 2))
    return dict(auroc=float(a), slope=float(sl), citl=float(citl), brier=brier,
                mean_pred=float(np.mean(p)), observed=float(np.mean(y)))

def paired_daucroc(res_full, res_age, nboot=NBOOT):
    """Paired bootstrap dAUROC(full - age) on the NHIS sample; single frozen run."""
    y = nhis["amd_self"].values
    lp_f = logit_np(nhis[PREDS].astype(float).values, res_full["coefficients"] and
                    np.array([res_full["coefficients"][k] for k in ["const"] + PREDS]))
    lp_a = logit_np(nhis[["age"]].astype(float).values,
                    np.array([res_age["coefficients"][k] for k in ["const", "age"]]))
    idx = np.arange(len(y))
    ds = np.empty(nboot)
    for b in range(nboot):
        ii = rng.choice(idx, size=len(idx), replace=True)
        yb = y[ii]
        af = auc(yb, 1 / (1 + np.exp(-lp_f[ii])))
        aa = auc(yb, 1 / (1 + np.exp(-lp_a[ii])))
        ds[b] = af - aa
    point = auc(y, 1 / (1 + np.exp(-lp_f))) - auc(y, 1 / (1 + np.exp(-lp_a)))
    lo, hi = np.quantile(ds, [0.025, 0.975])
    return dict(dAUROC=float(point), ci=[float(lo), float(hi)])

# gate: rebuild ORIGINAL definition from raw analytes and verify it equals the stored column
sex = 2 - nh["male"]  # male(1/0) -> RIAGENDR code (1=male, 2=female)
orig = ((nh["LBXTC"] >= 240) | ((sex == 1) & (nh["LBDHDD"] < 40)) | ((sex == 2) & (nh["LBDHDD"] < 50))
        | (nh["LBXTR"] >= 200) | (nh["LBDLDL"] >= 160))
has = nh[["LBXTC", "LBDHDD", "LBXTR", "LBDLDL"]].notna().any(axis=1)
orig_def = np.where(has, orig.fillna(False).astype(float), np.nan)
same = (orig_def[~np.isnan(orig_def)] == nh.loc[~np.isnan(orig_def), "dyslipidemia"]).all()
assert bool(same), "rebuilt original definition does not match stored column"

out = {}

# (A) TC/HDL-only definition, unweighted primary-estimand derivation
nhA = nh.copy()
nhA["dyslipidemia"] = tc_hdl_def(nhA)
resA, _ = fit_and_gate(nhA, "TC/HDL-only (full examined sample)")
resA["dAUROC_over_age"] = paired_daucroc(*_gA) if False else None
out["tc_hdl_only_unweighted"] = resA

# (B) original multi-analyte, fasting-subsample weighted derivation
nfast = nh[nh["cc_pred"] & nh["WTSAF2YR"].notna() & nh["dyslipidemia"].notna()].copy()
X = sm.add_constant(nfast[PREDS].astype(float), has_constant="add")
mB = sm.GLM(nfast["amd_self"].astype(float), X, family=sm.families.Binomial(),
            freq_weights=nfast["WTSAF2YR"] / 2).fit()
resB = dict(label="original multi-analyte, fasting subsample (WTSAF2YR/2)",
            n=int(len(nfast)), events=int(nfast["amd_self"].sum()),
            coefficients={k: float(v) for k, v in mB.params.items()},
            apparent_auroc=float(auc(nfast["amd_self"].values, mB.predict(X).values)))
lp_ext = logit_np(nhis[PREDS].astype(float).values, mB.params.values)
resB["external"] = metrics(nhis["amd_self"].values, 1 / (1 + np.exp(-lp_ext)))
out["multi_analyte_fasting_weighted"] = resB

# (C) TC/HDL-only, full-sample weighted derivation (WTMEC2YR/2)
nhC = nh.copy(); nhC["dyslipidemia"] = tc_hdl_def(nhC)
nc = nhC[nhC["cc_pred"] & nhC["dyslipidemia"].notna()].copy()
X = sm.add_constant(nc[PREDS].astype(float), has_constant="add")
mC = sm.GLM(nc["amd_self"].astype(float), X, family=sm.families.Binomial(),
            freq_weights=nc["WTMEC2YR"] / 2).fit()
resC = dict(label="TC/HDL-only, full-sample weighted (WTMEC2YR/2)",
            n=int(len(nc)), events=int(nc["amd_self"].sum()),
            coefficients={k: float(v) for k, v in mC.params.items()},
            apparent_auroc=float(auc(nc["amd_self"].values, mC.predict(X).values)))
lp_ext = logit_np(nhis[PREDS].astype(float).values, mC.params.values)
resC["external"] = metrics(nhis["amd_self"].values, 1 / (1 + np.exp(-lp_ext)))
out["tc_hdl_only_fulsample_weighted"] = resC

# paired dAUROC vs age for fork (A) and for the ORIGINAL definition (frozen coefficients)
ORIG = dict(const=-9.631670654242646, age=0.09447397035972187, male=-0.46566838200751537,
            smoke_former=0.3070134783615888, smoke_current=0.11785379506291842,
            obesity=0.16683794731138601, hypertension=-0.018509105840900424,
            diabetes=0.08900638922680451, dyslipidemia=0.2686274594590648)
# age-only frozen-equivalent: refit age-only in the SAME complete-case sample as each fork
def age_only_for(df):
    d = df.copy(); ok = d["cc_pred"] & d["dyslipidemia"].notna()
    d = d[ok].reset_index(drop=True)
    Xa = sm.add_constant(d[["age"]].astype(float), has_constant="add")
    ma = sm.GLM(d["amd_self"].astype(float), Xa, family=sm.families.Binomial()).fit()
    return ma, d

def dAUROC_pair(full_params, age_params):
    lp_f = logit_np(nhis[PREDS].astype(float).values, full_params)
    lp_a = logit_np(nhis[["age"]].astype(float).values, age_params)
    pf = 1 / (1 + np.exp(-lp_f)); pa = 1 / (1 + np.exp(-lp_a))
    y = nhis["amd_self"].values
    point = auc(y, pf) - auc(y, pa)
    idx = np.arange(len(y)); ds = np.empty(NBOOT)
    for b in range(NBOOT):
        ii = rng.choice(idx, size=len(idx), replace=True)
        ds[b] = auc(y[ii], pf[ii]) - auc(y[ii], pa[ii])
    lo, hi = np.quantile(ds, [0.025, 0.975])
    return dict(dAUROC=float(point), ci=[float(lo), float(hi)])

maA, dA = age_only_for(nhA)
out["tc_hdl_only_unweighted"]["dAUROC_over_age"] = dAUROC_pair(
    np.array([resA["coefficients"][k] for k in ["const"] + PREDS]),
    maA.params.values)
maC, _ = age_only_for(nhC)
out["tc_hdl_only_fulsample_weighted"]["dAUROC_over_age"] = dAUROC_pair(
    np.array([resC["coefficients"][k] for k in ["const"] + PREDS]), maC.params.values)

# gate: original-definition frozen coefficients must reproduce published external metrics
lp_orig = logit_np(nhis[PREDS].astype(float).values, np.array([ORIG[k] for k in ["const"] + PREDS]))
met_orig = metrics(nhis["amd_self"].values, 1 / (1 + np.exp(-lp_orig)))
assert abs(met_orig["auroc"] - 0.7737) < 5e-4 and abs(met_orig["slope"] - 0.8723) < 1e-3
out["gate_original_frozen"] = met_orig

with open(os.path.join(OUT, "sr_lipid_fork.json"), "w") as f:
    json.dump(out, f, indent=2)
print(json.dumps({k: (v if not isinstance(v, dict) else
                  {kk: (round(vv, 4) if isinstance(vv, float) else vv) for kk, vv in v.items() if kk != "coefficients"})
                 for k, v in out.items()}, indent=1, default=str))
print("DONE -> sr_lipid_fork.json")
