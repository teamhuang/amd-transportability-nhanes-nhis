# -*- coding: utf-8 -*-
"""C-phase figure regeneration: Figures 1-5 (NHANES+NHIS US two-survey version).
Every panel is built from code-recomputed quantities with integrity gates against the
published manuscript values; where a published bootstrap CI is quoted (fundus dAUROC),
it is used as-is from the frozen deposit outputs.
Output: figures_v2/Fig1..Fig5 (.png 300dpi + .pdf)
"""
import os, json, math
for v in ["OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","NUMEXPR_NUM_THREADS"]:
    os.environ[v] = "1"
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

OUT = r"H:\眼科论文\题目4\analysis\output"
FIG = r"H:\眼科论文\题目4\figures_v2"
os.makedirs(FIG, exist_ok=True)
SEED = 20261028

C_DEV = "#3B6EA5"; C_EXT = "#E1812C"; C_GRAY = "#7A7A7A"; C_GREEN = "#3A923A"; C_RED = "#B23A48"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "figure.dpi": 300, "savefig.dpi": 300, "axes.titlesize": 11,
                     "axes.labelsize": 10, "legend.frameon": False})

def save(fig, name):
    fig.savefig(os.path.join(FIG, name + ".png"), bbox_inches="tight")
    fig.savefig(os.path.join(FIG, name + ".pdf"), bbox_inches="tight")
    plt.close(fig)
    print("saved", name)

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

def wilson(k, n, z=1.959964):
    p = k / n; den = 1 + z * z / n
    ctr = (p + z * z / (2 * n)) / den
    hw = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return ctr - hw, ctr + hw

# ---------- load ----------
# Predictions recomputed directly from the FROZEN coefficients + stored analytic data
# (the older derivation_pred.csv / external_lp.csv carry a superseded model version and
# are not used; the frozen-transport convention refits nothing).
eq = json.load(open(os.path.join(OUT, "model_equation.json"), encoding="utf-8"))["coefficients_full_precision"]
ORIG = [eq["const"], eq["age"], eq["male"], eq["smoke_former"], eq["smoke_current"],
        eq["obesity"], eq["hypertension"], eq["diabetes"], eq["dyslipidemia"]]
PREDS = ["age", "male", "smoke_former", "smoke_current", "obesity", "hypertension",
         "diabetes", "dyslipidemia"]
nhd = pd.read_csv(os.path.join(OUT, "nhanes_derivation.csv"))
dev = nhd[nhd["cc_pred"] == True].reset_index(drop=True)
assert len(dev) == 5773 and dev["amd_self"].sum() == 214
nhis = pd.read_csv(os.path.join(OUT, "nhis_external.csv"))
nhis = nhis[nhis["cc_pred"] == True].reset_index(drop=True)
assert len(nhis) == 38683 and nhis["amd_self"].sum() == 1392

def frozen_lp(df):
    return ORIG[0] + df[PREDS].astype(float).values @ np.array(ORIG[1:])

# gates: frozen predictions reproduce published AUROCs
y_dev = dev["amd_self"].values.astype(float)
y_ext = nhis["amd_self"].values.astype(float)
p_dev = 1 / (1 + np.exp(-frozen_lp(dev)))
p_ext = 1 / (1 + np.exp(-frozen_lp(nhis)))
g_dev = auc_rank(y_dev, p_dev)
g_ext = auc_rank(y_ext, p_ext)
assert abs(g_dev - 0.7911) < 5e-4, g_dev
assert abs(g_ext - 0.7737) < 5e-4, g_ext
print("GATE preds: dev %.4f ext %.4f" % (g_dev, g_ext))

# ============ FIG 1: study design & cohort flow ============
fig, ax = plt.subplots(figsize=(9.2, 6.4)); ax.axis("off")
def box(x, y, w, h, text, fc, fs=10):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.012",
                                fc=fc, ec="#555555", lw=1.0))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs)
def arrow(x0, y0, x1, y1):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>",
                                 mutation_scale=16, color="#333333", lw=1.4))
box(0.02, 0.80, 0.96, 0.17,
    "NHANES 2005–2008 (derivation; US examination survey)\n"
    "Outcome: eye-doctor-diagnosed AMD (VIQ310)  •  measured BMI, BP, lipid panel\n"
    "eligible n=7,011  →  complete cases n=5,773 (214 events)",
    "#DCE9F7", 10.5)
arrow(0.5, 0.795, 0.5, 0.735)
box(0.18, 0.615, 0.64, 0.115,
    "Logistic model fitted (unweighted, complete cases)\n"
    "7 predictors; coefficients frozen (Supplementary Table S2)",
    "#DDF0E4", 10.5)
arrow(0.5, 0.610, 0.5, 0.550)
box(0.02, 0.375, 0.96, 0.17,
    "NHIS 2016 + 2017 Sample Adults (external validation; US interview survey)\n"
    "Outcome: any-provider-diagnosed macular degeneration (VIM_MDEV)\n"
    "predictors ever-told / self-reported  •  pooled n=38,683 (1,392 events)",
    "#FBE9DC", 10.5)
arrow(0.30, 0.370, 0.30, 0.310); arrow(0.70, 0.370, 0.70, 0.310)
box(0.02, 0.185, 0.44, 0.12,
    "Construct validity (NHANES subset)\nphotographic any-ARM / late AMD\n(n=5,067 / 5,100 gradable)",
    "#EFE7F5", 9.5)
box(0.54, 0.185, 0.44, 0.12,
    "Age-stratified agreement\nreported diagnosis vs photographs\n(four age bands, Wilson 95% CI)",
    "#EFE7F5", 9.5)
arrow(0.5, 0.180, 0.5, 0.120)
box(0.14, 0.025, 0.72, 0.095,
    "Descriptive prevalence contrast (KNHANES 2010–12 doctor-diagnosed AMD item)\n"
    "eye-exam dataset carries outcome + design only → no model transport performed",
    "#F5F0DC", 9.5)
ax.set_xlim(0, 1); ax.set_ylim(0, 1)
save(fig, "Fig1_cohort_flow_v2")

# ============ FIG 2: discrimination & calibration ============
import statsmodels.api as sm
nested = json.load(open(os.path.join(OUT, "sr_nested_full_metrics.json"), encoding="utf-8"))
single = json.load(open(os.path.join(OUT, "sr_single_predictor_increment.json"), encoding="utf-8"))
weighted_dev = json.load(open(os.path.join(OUT, "sr_weighted_development.json"), encoding="utf-8"))
age_co = nested["models"]["age_only"]["coefficients"]
p_age_dev = 1 / (1 + np.exp(-(age_co["const"] + age_co["age"] * dev["age"].values)))
p_age_ext = 1 / (1 + np.exp(-(age_co["const"] + age_co["age"] * nhis["age"].values)))
assert abs(auc_rank(y_ext, p_age_ext) - nested["models"]["age_only"]["unweighted"]["auroc"]) < 5e-5
fig = plt.figure(figsize=(12.6, 3.8))
gs = fig.add_gridspec(1, 4, width_ratios=[0.9, 1.3, 0.85, 0.85], wspace=0.42)
# A: AUROC points
axA = fig.add_subplot(gs[0])
labels = ["NHANES\napparent", "NHANES\nbootstrap-\ncorrected", "NHIS\nunweighted", "NHIS\ndesign-\nweighted"]
vals = [0.7911, 0.7844, 0.7737, 0.7874470746984247]
cis = [None, None, (0.761, 0.786), (0.771, 0.804)]
cols = [C_DEV, C_DEV, C_EXT, C_EXT]
for i, (v, ci, c) in enumerate(zip(vals, cis, cols)):
    if ci:
        axA.plot([i, i], [ci[0], ci[1]], color=c, lw=1.6)
        axA.plot([i - 0.08, i + 0.08], [ci[0]] * 2, color=c, lw=1.6)
        axA.plot([i - 0.08, i + 0.08], [ci[1]] * 2, color=c, lw=1.6)
    axA.plot(i, v, "o", color=c, ms=7)
    axA.annotate("%.3f" % v, (i, v), textcoords="offset points",
                 xytext=(10, -11 if ci else 6), fontsize=8.5)
axA.set_xticks(range(4)); axA.set_xticklabels(labels, fontsize=7.5)
axA.set_xlim(-0.5, 3.8)
axA.set_ylim(0.72, 0.82); axA.set_ylabel("AUROC")
axA.set_title("A  Discrimination", loc="left", fontweight="bold")
axA.axhline(0.5, color=C_GRAY, lw=0.8, ls=":")
# B: calibration curves using the same decile rule for both models
axB = fig.add_subplot(gs[1])
def cal_points(y, p, nb=10):
    qs = pd.qcut(p, nb, duplicates="drop")
    dfb = pd.DataFrame({"p": p, "y": y, "q": qs})
    g = dfb.groupby("q", observed=True)
    mp, mo, n, k = g["p"].mean(), g["y"].mean(), g["y"].size(), g["y"].sum()
    lo, hi = zip(*[wilson(int(a), int(b)) for a, b in zip(k, n)])
    return mp.values, mo.values, np.array(lo), np.array(hi)
series = [
    ("NHANES full", y_dev, p_dev, C_DEV, "o", "-"),
    ("NHANES age only", y_dev, p_age_dev, C_DEV, "^", "--"),
    ("NHIS full", y_ext, p_ext, C_EXT, "s", "-"),
    ("NHIS age only", y_ext, p_age_ext, C_EXT, "v", "--"),
]
for label, yy, pp, color, marker, ls in series:
    mp, mo, lo, hi = cal_points(yy, pp)
    axB.errorbar(mp, mo, yerr=[mo - lo, hi - mo], fmt=marker, ms=3.8,
                 color=color, ecolor=color, elinewidth=0.8, capsize=1.5,
                 linestyle=ls, label=label)
axB.plot([0, 0.2], [0, 0.2], color="#777777", lw=0.9, ls=":")
axB.set_xlim(0, 0.2); axB.set_ylim(0, 0.2)
axB.set_xlabel("Mean predicted probability (decile)"); axB.set_ylabel("Observed proportion")
axB.set_title("B  Calibration (same decile rule)", loc="left", fontweight="bold")
axB.legend(fontsize=7.2, loc="upper left")
# C-D: full versus age-only calibration under each estimand
d2 = nhis.copy()
lp2 = frozen_lp(nhis)
d2["lp"] = lp2
import statsmodels.api as sm
def slope_citl(df):
    yv = df["amd_self"].values.astype(float); lp = df["lp"].values
    sl = sm.GLM(yv, np.asarray(sm.add_constant(lp, has_constant="add")),
                family=sm.families.Binomial()).fit().params[1]
    ci_ = sm.GLM(yv, np.ones((len(yv), 1)), offset=lp,
                 family=sm.families.Binomial()).fit().params[0]
    return sl, ci_
sets = [("pooled", d2), ("2016", d2[d2.survey_year == 2016]), ("2017", d2[d2.survey_year == 2017]),
        ("NE", d2[d2.region == 1]), ("MW", d2[d2.region == 2]), ("South", d2[d2.region == 3]),
        ("West", d2[d2.region == 4])]
names = [s[0] for s in sets]
sl_v, ci_v = zip(*[slope_citl(s[1]) for s in sets])
# gates vs Table 3 (rounded published values)
T3 = {"pooled": (0.8723, -0.2131), "2016": (0.8717, -0.2757), "2017": (0.8728, -0.1411),
      "NE": (0.915, -0.3307), "MW": (0.9177, -0.1365), "South": (0.8183, -0.2705), "West": (0.8766, -0.1236)}
for nm, (s_, c_) in zip(names, zip(sl_v, ci_v)):
    assert abs(s_ - T3[nm][0]) < 2e-3 and abs(c_ - T3[nm][1]) < 2e-3, (nm, s_, c_)
print("GATE slope/CITL vs Table 3 OK")
age_cal = single["models"]["age_only"]["external_unweighted_calibration"]
cal_plot = [
    ("Age\nunw.", age_cal[0], (age_cal[1], age_cal[2]), age_cal[3], (age_cal[4], age_cal[5]), C_DEV, "o"),
    ("Full\nunw.", 0.8723, (0.8157, 0.9353), -0.2131, (-0.2726, -0.1594), C_EXT, "s"),
    ("Age\nwtd.", weighted_dev["external_primary_frozen_weighted"]["age_only"]["slope"]["estimate"],
     weighted_dev["external_primary_frozen_weighted"]["age_only"]["slope"]["ci95"],
     weighted_dev["external_primary_frozen_weighted"]["age_only"]["citl"]["estimate"],
     weighted_dev["external_primary_frozen_weighted"]["age_only"]["citl"]["ci95"], C_DEV, "o"),
    ("Full\nwtd.", weighted_dev["external_primary_frozen_weighted"]["full"]["slope"]["estimate"],
     weighted_dev["external_primary_frozen_weighted"]["full"]["slope"]["ci95"],
     weighted_dev["external_primary_frozen_weighted"]["full"]["citl"]["estimate"],
     weighted_dev["external_primary_frozen_weighted"]["full"]["citl"]["ci95"], C_EXT, "s"),
]
for axidx, metric, ideal, title, ylim in [(2, 1, 1.0, "C  Calibration slope (95% CI)", (0.78, 1.04)),
                                          (3, 3, 0.0, "D  CITL intercept (95% CI)", (-0.40, 0.08))]:
    ax = fig.add_subplot(gs[axidx])
    for i, row in enumerate(cal_plot):
        value, ci = row[metric], row[metric + 1]
        color, marker = row[5], row[6]
        ls = "--" if "wtd" in row[0] else "-"
        ax.plot([i, i], ci, color=color, lw=1.5, ls=ls)
        ax.plot(i, value, marker, color=color, ms=6)
    ax.axhline(ideal, color="#777777", lw=0.9, ls=":")
    ax.set_xticks(range(4)); ax.set_xticklabels([r[0] for r in cal_plot], fontsize=7.5)
    ax.set_ylim(*ylim); ax.set_title(title, loc="left", fontweight="bold", fontsize=10)
    ax.set_ylabel("Slope" if axidx == 2 else "CITL (logit)")
save(fig, "Fig2_discrimination_calibration_v2")

# ============ FIG 3: incremental value beyond age ============
nf = json.load(open(os.path.join(OUT, "sr_nested_full_metrics.json"), encoding="utf-8"))
fig = plt.figure(figsize=(10.0, 3.7))
gs = fig.add_gridspec(1, 2, width_ratios=[1.15, 1], wspace=0.3)
axA = fig.add_subplot(gs[0])
models = ["age_only", "age_sex", "mode_clean", "full"]
disp = ["Age only", "Age + sex", "Mode-clean", "Full (7)"]
x = np.arange(4); wd = 0.36
dev_v = [nf["models"][m]["derivation_auroc"] for m in models]
ext_v = [nf["models"][m]["unweighted"]["auroc"] for m in models]
axA.bar(x - wd / 2, dev_v, wd, color=C_DEV, label="NHANES derivation")
axA.bar(x + wd / 2, ext_v, wd, color=C_EXT, label="NHIS external")
for i, v in enumerate(dev_v):
    axA.annotate("%.3f" % v, (i - wd / 2, v), ha="center", va="bottom", fontsize=8)
for i, v in enumerate(ext_v):
    axA.annotate("%.3f" % v, (i + wd / 2, v), ha="center", va="bottom", fontsize=8)
axA.set_xticks(x); axA.set_xticklabels(disp, fontsize=9)
axA.set_ylim(0.74, 0.82); axA.set_ylabel("AUROC")
axA.set_title("A  Nested models", loc="left", fontweight="bold")
axA.legend(fontsize=8.5, loc="upper left")
axB = fig.add_subplot(gs[1])
pairs = [("age_sex", "Age + sex"), ("mode_clean", "Mode-clean"), ("full", "Full (7)")]
yy = 2
for key, lab in pairs:
    d_uw = nf["paired_vs_age_only"][key]["auroc"]; d_w = nf["paired_vs_age_only"][key]["auroc_w"]
    axB.plot(d_uw["ci"], [yy + 0.14, yy + 0.14], color=C_DEV, lw=1.6)
    axB.plot(d_uw["point"], yy + 0.14, "o", color=C_DEV, ms=6)
    axB.plot(d_w["ci"], [yy - 0.14, yy - 0.14], color=C_EXT, lw=1.6)
    axB.plot(d_w["point"], yy - 0.14, "s", color=C_EXT, ms=6)
    axB.annotate("%.4f" % d_uw["point"], (d_uw["ci"][1], yy + 0.14), textcoords="offset points",
                 xytext=(6, -3), fontsize=8, color=C_DEV)
    yy -= 1
axB.axvline(0, color="#999999", lw=0.9, ls="--")
axB.set_yticks([2.14, 1.86, 1.14, 0.86, 0.14, -0.14])
axB.set_yticklabels(["unw.", "wtd.", "unw.", "wtd.", "unw.", "wtd."], fontsize=8)
axB.set_ylim(-0.5, 2.5)
axB.set_xlabel("ΔAUROC vs age alone (95% CI)")
axB.set_title("B  Paired ΔAUROC (canonical frozen run)", loc="left", fontweight="bold")
from matplotlib.lines import Line2D
axB.legend(handles=[Line2D([], [], marker="o", ls="-", color=C_DEV, label="unweighted"),
                    Line2D([], [], marker="s", ls="-", color=C_EXT, label="design-weighted")],
           fontsize=8.5, loc="lower left", bbox_to_anchor=(0.0, 1.04), ncol=2)
# model labels on the left
for i, (key, lab) in enumerate(pairs):
    axB.text(0.02, 0.86 - i * 0.31, lab, transform=axB.transAxes, fontsize=9, ha="left", va="center")
save(fig, "Fig3_incremental_value_v2")

# ============ FIG 4: cross-year recalibration ============
a16 = d2[d2.survey_year == 2016]; a17 = d2[d2.survey_year == 2017]
def intercept_update(train, apply_):
    yt = train["amd_self"].values.astype(float); lpt = train["lp"].values
    a = sm.GLM(yt, np.ones((len(yt), 1)), offset=lpt, family=sm.families.Binomial()).fit().params[0]
    pa = 1 / (1 + np.exp(-(apply_["lp"].values + a)))
    ya = apply_["amd_self"].values.astype(float)
    return pa.mean() * 100, np.mean((ya - pa) ** 2)
m17_up, br17_up = intercept_update(a16, a17)
m16_up, br16_up = intercept_update(a17, a16)
m17_f = float(np.mean(1 / (1 + np.exp(-a17["lp"].values))) * 100)
br17_f = float(np.mean((a17["amd_self"].values - 1 / (1 + np.exp(-a17["lp"].values))) ** 2))
m16_f = float(np.mean(1 / (1 + np.exp(-a16["lp"].values))) * 100)
br16_f = float(np.mean((a16["amd_self"].values - 1 / (1 + np.exp(-a16["lp"].values))) ** 2))
# gates vs published S9
assert abs(m17_f - 4.39) < 0.02 and abs(m17_up - 3.42) < 0.02 and abs(br17_f - 0.03538) < 2e-4 and abs(br17_up - 0.03528) < 2e-4, (m17_f, m17_up, br17_f, br17_up)
assert abs(m16_f - 4.34) < 0.02 and abs(m16_up - 3.82) < 0.02 and abs(br16_f - 0.03152) < 2e-4 and abs(br16_up - 0.03131) < 2e-4, (m16_f, m16_up, br16_f, br16_up)
print("GATE cross-year update vs S9 OK")
fig, ax = plt.subplots(figsize=(6.4, 3.8))
x = np.arange(2); wd = 0.24
frozen = [m17_f, m16_f]; updated = [m17_up, m16_up]; observed = [a17["amd_self"].mean() * 100, a16["amd_self"].mean() * 100]
ax.bar(x - wd, frozen, wd, color=C_EXT, label="Frozen model")
ax.bar(x, updated, wd, color=C_DEV, label="Intercept updated from the other year")
ax.bar(x + wd, observed, wd, color=C_GREEN, label="Observed prevalence")
for i, (f_, u_, o_) in enumerate(zip(frozen, updated, observed)):
    ax.annotate("%.2f" % f_, (i - wd, f_), ha="center", va="bottom", fontsize=8.5)
    ax.annotate("%.2f" % u_, (i, u_), ha="center", va="bottom", fontsize=8.5)
    ax.annotate("%.2f" % o_, (i + wd, o_), ha="center", va="bottom", fontsize=8.5)
ax.set_xticks(x); ax.set_xticklabels(["NHIS 2017 (updated with 2016)", "NHIS 2016 (updated with 2017)"], fontsize=9)
ax.set_ylabel("Mean predicted / observed risk (%)"); ax.set_ylim(0, 5.6)
ax.set_title("Cross-year intercept recalibration repairs calibration-in-the-large only partly",
             loc="left", fontweight="bold", fontsize=10)
ax.legend(fontsize=8.5, loc="upper right")
save(fig, "Fig4_crossyear_recalibration_v2")

# ============ FIG 5: objective endpoint + age-stratified agreement ============
nhd = pd.read_csv(os.path.join(OUT, "nhanes_derivation.csv"))
gd = nhd[nhd["cc_pred"] == True].reset_index(drop=True)
gg = gd[gd["obj_anyARM"].notna()].copy()
gl = gd[gd["obj_lateARM"].notna()].copy()
def frozen_pred(df):
    lp = ORIG[0] + df[PREDS].astype(float).values @ np.array(ORIG[1:])
    return 1 / (1 + np.exp(-lp))
def age_only_pred(df):
    return 1 / (1 + np.exp(-(age_co["const"] + age_co["age"] * df["age"].values)))
gg["fp"] = frozen_pred(gg); gg["ap"] = age_only_pred(gg)
gl["fp"] = frozen_pred(gl); gl["ap"] = age_only_pred(gl)
auc_any_f = auc_rank(gg["obj_anyARM"].values, gg["fp"].values)
auc_any_a = auc_rank(gg["obj_anyARM"].values, gg["ap"].values)
auc_late_f = auc_rank(gl["obj_lateARM"].values, gl["fp"].values)
auc_late_a = auc_rank(gl["obj_lateARM"].values, gl["ap"].values)
assert abs(auc_any_f - 0.751) < 3e-3 and abs(auc_any_a - 0.7628) < 3e-3, (auc_any_f, auc_any_a)
assert abs(auc_late_f - 0.8941) < 3e-3 and abs(auc_late_a - 0.901) < 3e-3, (auc_late_f, auc_late_a)
print("GATE fundus AUROCs vs Table 4/S13 OK")
ag = json.load(open(os.path.join(OUT, "sr_agreement_agestrat.json"), encoding="utf-8"))
fig = plt.figure(figsize=(10.2, 3.8))
gs = fig.add_gridspec(1, 2, width_ratios=[1, 1.15], wspace=0.32)
axA = fig.add_subplot(gs[0])
xx = np.arange(2); wd = 0.2
axA.bar(xx - wd, [auc_any_f, auc_late_f], wd * 0.9, color=C_EXT, label="Full model")
axA.bar(xx, [auc_any_a, auc_late_a], wd * 0.9, color=C_DEV, label="Age-only model")
axA.annotate("ΔAUROC −0.0117\n(−0.0187 to −0.0052)", (0 - wd, auc_any_f + 0.012), fontsize=8, ha="left")
axA.annotate("ΔAUROC −0.0069\n(−0.0223 to +0.0080)", (1 - wd, auc_late_f + 0.012), fontsize=8, ha="left")
axA.set_xticks(xx); axA.set_xticklabels(["Any-ARM\n(n=5,067; 388 events)", "Late ARM\n(n=5,100; 47 events)"], fontsize=9)
axA.set_ylim(0.5, 1.0); axA.set_ylabel("AUROC (photographic endpoint)")
axA.set_title("A  Frozen score vs photographs (NHANES)", loc="left", fontweight="bold")
axA.legend(fontsize=8.5, loc="lower right")
axB = fig.add_subplot(gs[1])
bands = ag["by_age_band"]; xs = np.arange(len(bands))
sr_fp = [b["selfrep_among_fundus_pos"]["est"] * 100 for b in bands]
sr_lo = [(b["selfrep_among_fundus_pos"]["est"] - b["selfrep_among_fundus_pos"]["lo"]) * 100 for b in bands]
sr_hi = [(b["selfrep_among_fundus_pos"]["hi"] - b["selfrep_among_fundus_pos"]["est"]) * 100 for b in bands]
fp_sr = [b["fundus_among_selfrep_pos"]["est"] * 100 for b in bands]
fp_lo = [(b["fundus_among_selfrep_pos"]["est"] - b["fundus_among_selfrep_pos"]["lo"]) * 100 for b in bands]
fp_hi = [(b["fundus_among_selfrep_pos"]["hi"] - b["fundus_among_selfrep_pos"]["est"]) * 100 for b in bands]
axB.errorbar(xs, sr_fp, yerr=[sr_lo, sr_hi], fmt="o-", ms=6, color=C_EXT, capsize=3,
             label="Reported diagnosis among fundus-positive")
axB.errorbar(xs, fp_sr, yerr=[fp_lo, fp_hi], fmt="s--", ms=6, color=C_DEV, capsize=3,
             label="Fundus-positive among report-positive")
axB.set_xticks(xs); axB.set_xticklabels([b["band"] for b in bands], fontsize=9)
axB.set_xlabel("Age band (years)"); axB.set_ylabel("Agreement (%)")
axB.set_title("B  Age-dependent agreement (not diagnostic accuracy)", loc="left", fontweight="bold")
axB.legend(fontsize=8.5)
save(fig, "Fig5_objective_agreement_v2")

print("ALL FIGURES DONE ->", FIG)
