# -*- coding: utf-8 -*-
"""K1: inspect KNHANES EYE .sav files — find macular-degeneration / AMD items
and any fundus-grading variables; dump full variable dictionaries for audit."""
import sys, io, os, json
import pyreadstat

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

BASE = r"H:\眼科论文\题目4"
FILES = [
    (f"{BASE}\\KNHANES\\hn08_eye.sav", "KNHANES2008"),
    (f"{BASE}\\KNHANES\\hn09_eye.sav", "KNHANES2009"),
    (f"{BASE}\\KNHANES\\hn10_eye.sav", "KNHANES2010"),
    (f"{BASE}\\KNHANES\\hn11_eye.sav", "KNHANES2011"),
    (f"{BASE}\\KNHANES\\hn12_eye.sav", "KNHANES2012"),
    (f"{BASE}\\analysis_knhanes\\data_raw\\eye17_21\\HN17\\HN17_EYE.sav", "KNHANES2017"),
    (f"{BASE}\\analysis_knhanes\\data_raw\\eye17_21\\HN18\\HN18_EYE.sav", "KNHANES2018"),
    (f"{BASE}\\analysis_knhanes\\data_raw\\eye17_21\\HN19\\HN19_EYE.sav", "KNHANES2019"),
    (f"{BASE}\\analysis_knhanes\\data_raw\\eye17_21\\HN20\\HN20_EYE.sav", "KNHANES2020"),
    (f"{BASE}\\analysis_knhanes\\data_raw\\eye17_21\\HN21\\HN21_EYE.sav", "KNHANES2021"),
]

MACULA_KEYS = ["macular", "amd", "황반", "변성", "macula"]
FUNDUS_KEYS = ["fundus", "안저", "안저검사", "retin", "망막"]

out_md = io.open(f"{BASE}\\analysis_knhanes\\output\\eye_variable_dictionary.md", "w", encoding="utf-8")
out_md.write("# KNHANES EYE variable dictionary (all years present locally)\n\n")

for path, label in FILES:
    if not os.path.exists(path):
        print(f"[{label}] FILE MISSING: {path}")
        continue
    try:
        df, meta = pyreadstat.read_sav(path, metadataonly=True)
    except Exception as e:
        print(f"[{label}] READ ERROR: {e}")
        continue
    labels = meta.column_names_to_labels or {}
    out_md.write(f"\n## {label} — {os.path.basename(path)} — {meta.number_rows} rows x {meta.number_columns} cols\n\n")
    out_md.write("| Variable | Label |\n| --- | --- |\n")
    hits, fundus_hits = [], []
    for var in meta.column_names:
        lab = labels.get(var) or ""
        out_md.write(f"| `{var}` | {lab} |\n")
        low = (var + " " + lab).lower()
        if any(k.lower() in low for k in MACULA_KEYS):
            hits.append((var, lab))
        if any(k.lower() in low for k in FUNDUS_KEYS):
            fundus_hits.append((var, lab))
    print(f"\n=== [{label}] {meta.number_rows} rows x {meta.number_columns} cols ===")
    print("  MACULA/AMD candidate variables:")
    for var, lab in hits:
        vl = meta.variable_value_labels.get(var, {})
        print(f"    {var}: {lab}  | value labels: {json.dumps(vl, ensure_ascii=False)[:400]}")
    print("  FUNDUS/RETINA candidate variables:")
    for var, lab in fundus_hits[:15]:
        print(f"    {var}: {lab}")
    if not hits:
        print("    (none matched)")

out_md.close()
print("\nFull dictionary written to analysis_knhanes/output/eye_variable_dictionary.md")
