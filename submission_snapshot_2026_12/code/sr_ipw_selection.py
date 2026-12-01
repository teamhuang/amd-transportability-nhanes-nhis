# -*- coding: utf-8 -*-
"""A6: Complete-case selection-bias sensitivity via stabilized IPW (new analysis).
Selection model: P(included | age, male, outcome, cycle) fitted on all 7,011 eligible rows
(outcome-inclusive selection model, Seaman & White convention). Stabilized weights applied
to the NHANES derivation refit; NHIS transport unchanged. Original complete-case analysis
retained as primary.
Output: analysis/output/sr_ipw_selection.json
"""
import os, json
for v in ["OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","NUMEXPR_NUM_THREADS"]:
    os.environ[v]="1"
import numpy as np, pandas as pd, statsmodels.api as sm

OUT = r"H:\眼科论文\题目4\analysis\output"
nh = pd.read_csv(os.path.join(OUT, "nhanes_derivation.csv"))
nhis = pd.read_csv(os.path.join(OUT, "nhis_external.csv"))
nhis = nhis[nhis["cc_pred"] == True].reset_index(drop=True)
assert len(nh) == 7011 and len(nhis) == 38683

A = (nh["cc_pred"] == True).astype(float).values
y_all = nh["amd_self"].values.astype(float)

# selection model on ALL eligible rows (outcome-inclusive)
Xs = np.column_stack([np.ones(len(nh)), nh["age"], nh["male"], y_all, nh["SDDSRVYR"]])
ms = sm.GLM(A, Xs, family=sm.families.Binomial()).fit()
ps = ms.predict(Xs)
pA = A.mean()
w_stab = np.where(A == 1, pA / ps, np.nan)
incl = w_stab[A == 1]
kish_ess = float(incl.sum() ** 2 / (incl ** 2).sum())

# gate: unweighted refit on complete cases reproduces published coefficients
cc = nh[nh["cc_pred"] == True].reset_index(drop=True)
PREDS = ["age", "male", "smoke_former", "smoke_current", "obesity", "hypertension",
         "diabetes", "dyslipidemia"]
X0 = np.asarray(sm.add_constant(cc[PREDS].astype(float), has_constant="add"))
m0 = sm.GLM(cc["amd_self"].values.astype(float), X0, family=sm.families.Binomial()).fit()
assert abs(m0.params[1] - 0.09447397) < 1e-4, m0.params[1]

# IPW-weighted refit on the same complete cases
m1 = sm.GLM(cc["amd_self"].values.astype(float), X0, family=sm.families.Binomial(),
            freq_weights=incl).fit()

def auc_rank(y, p):
    ranks = pd.Series(p).rank(method="average").values
    n1 = y.sum(); n0 = len(y) - n1
    return (ranks[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)

def transport(beta):
    lp = beta[0] + nhis[PREDS].astype(float).values @ beta[1:]
    p = 1 / (1 + np.exp(-lp))
    y = nhis["amd_self"].values.astype(float)
    Xs2 = np.asarray(sm.add_constant(lp, has_constant="add"))
    sl = sm.GLM(y, Xs2, family=sm.families.Binomial()).fit().params[1]
    ci = sm.GLM(y, np.ones((len(y), 1)), offset=lp, family=sm.families.Binomial()).fit().params[0]
    return dict(auroc=float(auc_rank(y, p)), slope=float(sl), citl=float(ci),
                brier=float(np.mean((y - p) ** 2)), mean_pred=float(p.mean()),
                observed=float(y.mean()))

prev_tbl = dict(
    included_unweighted=float(cc["amd_self"].mean()),
    excluded_unweighted=float(nh.loc[nh["cc_pred"] == False, "amd_self"].mean()),
    all_eligible_unweighted=float(y_all.mean()),
    included_ipw_weighted=float(np.average(cc["amd_self"], weights=incl)))

out = dict(
    selection_model=dict(
        formula="included ~ age + male + amd_self(outcome) + cycle",
        coefficients={k: float(v) for k, v in
                      zip(["const", "age", "male", "amd_self", "cycle_2007_08"], ms.params)},
        pA=float(pA)),
    weights=dict(min=float(incl.min()), median=float(np.median(incl)), max=float(incl.max()),
                 kish_ess=kish_ess, n_included=int((A == 1).sum()), n_excluded=int((A == 0).sum())),
    prevalence=prev_tbl,
    gate_complete_case=dict(coefficients={k: float(v) for k, v in
                            zip(["const"] + PREDS, m0.params)}),
    ipw_derivation=dict(coefficients={k: float(v) for k, v in
                        zip(["const"] + PREDS, m1.params)},
                        external=transport(m1.params)),
    complete_case_external=transport(m0.params),
    note="Stabilized IPW for complete-case selection; outcome included in the selection model; "
         "weights trimmed at none (distribution reported). Primary analysis remains unweighted "
         "complete-case per the TRIPOD individual-risk convention.")
with open(os.path.join(OUT, "sr_ipw_selection.json"), "w") as f:
    json.dump(out, f, indent=2)
print(json.dumps(out, indent=1, default=str)[:2400])
print("DONE -> sr_ipw_selection.json")
