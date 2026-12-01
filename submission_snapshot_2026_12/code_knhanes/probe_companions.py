# -*- coding: utf-8 -*-
"""K2b: probe companion KNHANES files (ALL/HE .sav) the moment they arrive.
Scans KNHANES folder (and subfolders) for non-EYE .sav files, dumps variable
dictionaries, and identifies candidate predictor variables by keyword matching.
Output: analysis_knhanes/output/companion_variable_dictionary.md + candidates json.
Run: python analysis_knhanes/scripts/probe_companions.py
"""
import sys, io, os, json, glob
import pyreadstat

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
BASE = r"H:\眼科论文\题目4\KNHANES"
OUTD = r"H:\眼科论文\题目4\analysis_knhanes\output"

CANDIDATES = {
    "bmi": ["BMI", "체질량", "HE_BMI"],
    "sbp": ["SBP", "수축기", "HE_SBP", "HE_sbp", "HE_sbp1"],
    "dbp": ["DBP", "이완기", "HE_DBP", "HE_dbp"],
    "glucose": ["GLU", "혈당", "HE_glu", "fasting"],
    "hba1c": ["HbA1c", "당화혈"],
    "tc": ["TC", "콜레스테롤", "HE_chol", "HE_TC", "total cholesterol"],
    "hdl": ["HDL", "HE_HDL"],
    "tg": ["TG", "중성지방", "HE_TG"],
    "ldl": ["LDL", "HE_LDL"],
    "smoking": ["SMQ", "SMK", "흡연", "smok"],
    "dm_dx": ["당뇨병 진단", "당뇨병 의사", "DJ4", "DJ8", "DI1", "당뇨병 이환"],
    "htn_dx": ["고혈압 진단", "고혈압 의사", "HE_HP", "고혈압 이환"],
    "dlp_dx": ["고지혈증", "이상지질혈증", "고콜레스테롤"],
    "sex": ["sex", "성별"],
    "id": ["ID", "개인아이디"],
}

files = []
for root, _, fs in os.walk(BASE):
    for f in fs:
        if f.lower().endswith(".sav") and "eye" not in f.lower():
            files.append(os.path.join(root, f))
files.sort()
if not files:
    print("NO companion .sav files found in", BASE)
    sys.exit(0)

md = io.open(os.path.join(OUTD, "companion_variable_dictionary.md"), "w", encoding="utf-8")
cands = {}
for path in files:
    rel = os.path.relpath(path, BASE)
    try:
        df, meta = pyreadstat.read_sav(path, metadataonly=True)
    except Exception as e:
        print(f"[{rel}] READ ERROR: {e}")
        continue
    labels = meta.column_names_to_labels or {}
    print(f"\n=== {rel}: {meta.number_rows} rows x {meta.number_columns} cols ===")
    md.write(f"\n## {rel} — {meta.number_rows} rows x {meta.number_columns} cols\n\n| Variable | Label |\n| --- | --- |\n")
    for var in meta.column_names:
        lab = labels.get(var) or ""
        md.write(f"| `{var}` | {lab} |\n")
    hits = {}
    for key, kws in CANDIDATES.items():
        for var in meta.column_names:
            low = (var + " " + (labels.get(var) or "")).lower()
            if any(k.lower() in low for k in kws):
                hits.setdefault(key, []).append(f"{var} = {labels.get(var)}")
    cands[rel] = hits
    print("  candidates:", json.dumps({k: v[:3] for k, v in hits.items()}, ensure_ascii=False, indent=1))
md.close()
with open(os.path.join(OUTD, "companion_candidates.json"), "w", encoding="utf-8") as f:
    json.dump(cands, f, ensure_ascii=False, indent=1)
print("\nDictionary -> companion_variable_dictionary.md ; candidates -> companion_candidates.json")
