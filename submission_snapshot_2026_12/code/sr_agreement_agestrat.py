# -*- coding: utf-8 -*-
"""Age-stratified agreement between photographic any-ARM and self-reported AMD (NHANES).
Bands 40-54 / 55-64 / 65-74 / 75+. Metrics (agreement between operational definitions,
NOT diagnostic accuracy): self-report+ among fundus+; fundus+ among self-report+;
positive agreement (PPV-type); negative agreement (NPV-type); Wilson 95% CIs.
Also: reported-diagnosis prevalence by band among fundus+ vs fundus- participants.
Output: analysis/output/sr_agreement_agestrat.json
"""
import os, json
import numpy as np, pandas as pd

OUT = r"H:\眼科论文\题目4\analysis\output"
nh = pd.read_csv(os.path.join(OUT, "nhanes_derivation.csv"))
d = nh[nh["cc_pred"] == True].reset_index(drop=True)
g = d[d["obj_anyARM"].notna()].copy()
g["fundus"] = (g["obj_anyARM"] == 1).astype(int)
g["selfrep"] = (g["amd_self"] == 1).astype(int)
assert len(g) == 5067 and g["fundus"].sum() == 388

BANDS = [(40, 54), (55, 64), (65, 74), (75, 150)]

def wilson(k, n, z=1.959964):
    if n == 0:
        return (float("nan"),) * 3
    p = k / n
    den = 1 + z * z / n
    ctr = (p + z * z / (2 * n)) / den
    hw = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return p, ctr - hw, ctr + hw

rows = []
for lo, hi in BANDS:
    b = g[(g["age"] >= lo) & (g["age"] <= hi)]
    fp = b[b["fundus"] == 1]; sp = b[b["selfrep"] == 1]
    sr_among_fp = wilson(fp["selfrep"].sum(), len(fp))
    fp_among_sr = wilson(sp["fundus"].sum(), len(sp))
    ppv = wilson(fp["selfrep"].sum(), len(fp))           # positive agreement (PPV-type)
    tn = b[(b["fundus"] == 0) & (b["selfrep"] == 0)]
    npv = wilson(len(tn), len(b[b["fundus"] == 0]))      # negative agreement (NPV-type)
    rows.append(dict(band=f"{lo}-{hi if hi < 150 else '+'}", n=int(len(b)),
                     fundus_pos=int(len(fp)), selfrep_pos=int(len(sp)),
                     both_pos=int(((b["fundus"] == 1) & (b["selfrep"] == 1)).sum()),
                     selfrep_among_fundus_pos=dict(est=sr_among_fp[0], lo=sr_among_fp[1], hi=sr_among_fp[2]),
                     fundus_among_selfrep_pos=dict(est=fp_among_sr[0], lo=fp_among_sr[1], hi=fp_among_sr[2]),
                     positive_agreement=dict(est=ppv[0], lo=ppv[1], hi=ppv[2]),
                     negative_agreement=dict(est=npv[0], lo=npv[1], hi=npv[2]),
                     fundus_prevalence=float(b["fundus"].mean()),
                     selfrep_prevalence=float(b["selfrep"].mean())))

# overall for comparison
fp = g[g["fundus"] == 1]; sp = g[g["selfrep"] == 1]
sr_fp = wilson(fp["selfrep"].sum(), len(fp))
fp_sr = wilson(sp["fundus"].sum(), len(sp))
tn = g[(g["fundus"] == 0) & (g["selfrep"] == 0)]
npv_o = wilson(len(tn), len(g[g["fundus"] == 0]))

out = dict(
    note="Agreement between photographic any-ARM (OPDUARM>=1, worst eye) and self-reported "
         "AMD diagnosis (VIQ310==1). These are agreement figures between operational definitions, "
         "not diagnostic accuracy; the two constructs differ in time point and disease definition.",
    overall=dict(n=int(len(g)), fundus_pos=int(len(fp)), selfrep_pos=int(len(sp)),
                 both_pos=int(((g["fundus"] == 1) & (g["selfrep"] == 1)).sum()),
                 selfrep_among_fundus_pos=dict(est=sr_fp[0], lo=sr_fp[1], hi=sr_fp[2]),
                 fundus_among_selfrep_pos=dict(est=fp_sr[0], lo=fp_sr[1], hi=fp_sr[2]),
                 negative_agreement=dict(est=npv_o[0], lo=npv_o[1], hi=npv_o[2])),
    by_age_band=rows)
with open(os.path.join(OUT, "sr_agreement_agestrat.json"), "w") as f:
    json.dump(out, f, indent=2)
for r in rows:
    print(r["band"], "n", r["n"], "fp", r["fundus_pos"], "sr", r["selfrep_pos"],
          "sr|fp %.3f (%.3f-%.3f)" % (r["selfrep_among_fundus_pos"]["est"], r["selfrep_among_fundus_pos"]["lo"], r["selfrep_among_fundus_pos"]["hi"]),
          "fp|sr %.3f (%.3f-%.3f)" % (r["fundus_among_selfrep_pos"]["est"], r["fundus_among_selfrep_pos"]["lo"], r["fundus_among_selfrep_pos"]["hi"]))
print("overall: sr|fp %.3f (%.3f-%.3f)" % (sr_fp[0], sr_fp[1], sr_fp[2]))
print("DONE -> sr_agreement_agestrat.json")
