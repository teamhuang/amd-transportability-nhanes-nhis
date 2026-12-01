# -*- coding: utf-8 -*-
"""K1b: locate design vars (weight/PSU/stratum/age/sex) in EYE files and
verify E_AMD_dg (self-report AMD dx) / E_AMD (photo-graded) distributions."""
import sys, io, os
import pyreadstat

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
BASE = r"H:\眼科论文\题目4"
FILES = [
    (f"{BASE}\\KNHANES\\hn08_eye.sav", "2008"),
    (f"{BASE}\\KNHANES\\hn09_eye.sav", "2009"),
    (f"{BASE}\\KNHANES\\hn10_eye.sav", "2010"),
    (f"{BASE}\\KNHANES\\hn11_eye.sav", "2011"),
    (f"{BASE}\\KNHANES\\hn12_eye.sav", "2012"),
    (f"{BASE}\\analysis_knhanes\\data_raw\\eye17_21\\HN17\\HN17_EYE.sav", "2017"),
    (f"{BASE}\\analysis_knhanes\\data_raw\\eye17_21\\HN18\\HN18_EYE.sav", "2018"),
    (f"{BASE}\\analysis_knhanes\\data_raw\\eye17_21\\HN19\\HN19_EYE.sav", "2019"),
    (f"{BASE}\\analysis_knhanes\\data_raw\\eye17_21\\HN20\\HN20_EYE.sav", "2020"),
    (f"{BASE}\\analysis_knhanes\\data_raw\\eye17_21\\HN21\\HN21_EYE.sav", "2021"),
]
DESIGN_KEYS = ["wt", "psu", "strat", "kmeapt", "kstrata", "dong", "age", "sex", "id", "year"]
AMD_REPORT_VARS = ["E_AMD_dg", "E_AMD_DG", "EAMD_DG"]

for path, yr in FILES:
    df, meta = pyreadstat.read_sav(path, metadataonly=True)
    names = list(meta.column_names)
    labels = meta.column_names_to_labels or {}
    design = [n for n in names if any(k in n.lower() for k in DESIGN_KEYS)]
    report_hits = [n for n in names if n.lower() in [v.lower() for v in AMD_REPORT_VARS] or (labels.get(n) and "의사진단" in str(labels.get(n)) and "황반" in str(labels.get(n)))]
    print(f"\n=== {yr}: {meta.number_rows} rows x {meta.number_columns} cols ===")
    print("  design/age/sex vars:", [(n, labels.get(n)) for n in design][:25])
    print("  self-report AMD dx hits:", report_hits)

# distributions of the self-report + grading vars in years that have them
for path, yr in [
    (f"{BASE}\\KNHANES\\hn10_eye.sav", "2010"),
    (f"{BASE}\\KNHANES\\hn11_eye.sav", "2011"),
    (f"{BASE}\\KNHANES\\hn12_eye.sav", "2012"),
    (f"{BASE}\\analysis_knhanes\\data_raw\\eye17_21\\HN17\\HN17_EYE.sav", "2017"),
]:
    df, meta = pyreadstat.read_sav(path)
    print(f"\n--- {yr} distributions ---")
    for var in ["E_AMD_dg", "E_VS_ELY", "E_VS_LATE", "E_AMD", "age", "sex", "wt_he", "WT_HE", "wt_hs", "WT_HS", "kmeapt", "KMEAPT", "kstrata", "KSTRATA"]:
        if var in df.columns:
            vc = df[var].value_counts(dropna=False).sort_index()
            print(f"  {var}: n_valid={df[var].notna().sum()}; {dict(list(vc.items())[:12])}")
