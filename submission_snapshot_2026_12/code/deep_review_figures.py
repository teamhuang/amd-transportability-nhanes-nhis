from pathlib import Path
import shutil,json
root=Path(__file__).parent
scratch=root/'deep_review_figure_work';data=scratch/'data';plots=scratch/'figures';data.mkdir(parents=True,exist_ok=True);plots.mkdir(exist_ok=True)
for f in (root/'analysis/output').glob('*.json'):shutil.copy2(f,data/f.name)
for name in ['nhanes_derivation.csv','nhis_external.csv']:shutil.copy2(root/'analysis/output'/name,data/name)
datafile=data/'sr_nested_full_metrics.json';nf=json.loads(datafile.read_text(encoding='utf-8'));audit=json.loads((root/'深度审校_20261201/weighted_auc_tie_audit.json').read_text(encoding='utf-8'))
for model in ['age_only','age_sex','mode_clean','full']:nf['models'][model]['weighted']['auroc']=audit['point_weighted_auroc'][model]
for model in ['age_sex','mode_clean','full']:nf['paired_vs_age_only'][model]['auroc_w']=audit['deltas'][model]
datafile.write_text(json.dumps(nf),encoding='utf-8')
s=(root/'analysis/scripts/make_figures_v2.py').read_text(encoding='utf-8')
prefix=s[:s.index('# ============ FIG 1:')]
fig2=s[s.index('# ============ FIG 2:'):s.index('# ============ FIG 3:')]
start=s.index('# ============ FIG 3:');end=s.index('# ============',start+20);fig3=s[start:end]
prefix=prefix.replace('OUT = r"H:\\眼科论文\\题目4\\analysis\\output"','OUT = '+repr(str(data))).replace('FIG = r"H:\\眼科论文\\题目4\\figures_v2"','FIG = '+repr(str(plots)))
assert 'OUT = '+repr(str(data)) in prefix and 'FIG = '+repr(str(plots)) in prefix
fig2=fig2.replace('0.7737, 0.7875]', '0.7737, 0.7874470746984247]')
exec(compile(prefix+fig2+fig3,'deep_review_figures.py','exec'),{})
dest=root/'深度审校_20261201/主文独立图'
for old,new in [('Fig2_discrimination_calibration_v2','Fig2_discrimination_calibration'),('Fig3_incremental_value_v2','Fig3_incremental_value')]:
    for ext in ['.png','.pdf']:shutil.copy2(plots/(old+ext),dest/(new+ext))
