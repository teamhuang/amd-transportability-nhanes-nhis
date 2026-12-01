# -*- coding: utf-8 -*-
"""Export KNHANES 2010-2012 self-reported AMD (E_AMD_dg) + design vars for R survey analysis.
Codes verified against the .sav files directly: E_AMD_dg 1=yes, 2=no, 9=no-response(40+).
Weights: wt_itvex (health-interview+exam weight, present in EYE files); pooled 3 years -> /3.
Output: analysis_knhanes/output/knhanes_sr_2010_2012.csv + audit json.
"""
import os, json
import numpy as np, pandas as pd, pyreadstat

BASE = r"H:\眼科论文\题目4"
OUTD = os.path.join(BASE, "analysis_knhanes", "output")
os.makedirs(OUTD, exist_ok=True)
FILES = [(BASE + r"\KNHANES\hn10_eye.sav", 2010),
         (BASE + r"\KNHANES\hn11_eye.sav", 2011),
         (BASE + r"\KNHANES\hn12_eye.sav", 2012)]

frames = []
audit = {}
for path, yr in FILES:
    df, meta = pyreadstat.read_sav(path)
    lab = meta.column_names_to_labels
    o = pd.DataFrame({
        "age": df["age"], "sex": df["sex"],
        "amd_dg_raw": df["E_AMD_dg"],
        "wt": df["wt_itvex"] / 3.0,
        "psu": df["psu"], "kstrata": df["kstrata"], "year": yr})
    o["wt"] = o["wt"].astype(float)
    # eligible: age >= 40, outcome valid (1/2); 9 = no response -> missing
    o = o[o["age"] >= 40].copy()
    o["amd_self"] = np.where(o["amd_dg_raw"].isin([1, 2]), (o["amd_dg_raw"] == 1).astype(float), np.nan)
    audit[str(yr)] = dict(
        rows_40plus=int(len(o)),
        dg_dist={str(int(k)) if not pd.isna(k) else "NA": int(v)
                 for k, v in o["amd_dg_raw"].value_counts(dropna=False).sort_index().items()},
        n_valid=int(o["amd_self"].notna().sum()),
        events=int((o["amd_self"] == 1).sum()),
        wt_nonmissing=int(o["wt"].notna().sum()),
        n_strata=int(o["kstrata"].nunique()), n_psu=int(o.groupby(["year", "kstrata"])["psu"].nunique().sum()),
        wt_label=str(lab.get("wt_itvex")))
    frames.append(o)

allk = pd.concat(frames, ignore_index=True)
out = allk[["age", "sex", "amd_self", "wt", "psu", "kstrata", "year"]]
out.to_csv(os.path.join(OUTD, "knhanes_sr_2010_2012.csv"), index=False)
audit["pooled"] = dict(n=int(len(out)), n_valid=int(out["amd_self"].notna().sum()),
                       events=int((out["amd_self"] == 1).sum()),
                       unweighted_prev=float(out["amd_self"].mean()))
with open(os.path.join(OUTD, "knhanes_sr_export_audit.json"), "w") as f:
    json.dump(audit, f, indent=2)
print(json.dumps(audit, indent=1))
print("DONE -> knhanes_sr_2010_2012.csv")
