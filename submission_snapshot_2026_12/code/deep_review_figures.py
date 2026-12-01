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
fig3=fig3.replace('Mode-clean','Matched')
exec(compile(prefix+fig2+fig3,'deep_review_figures.py','exec'),{})
# Redraw Fig. 3 using point estimates instead of truncated bars and place model labels outside confidence intervals.
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
plt.rcParams.update({'font.family':'sans-serif','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'savefig.dpi':300})
fig,(a,b)=plt.subplots(1,2,figsize=(10,3.6),gridspec_kw={'width_ratios':[1,1.2]},layout='constrained')
names=['Age only','Age + sex','Matched','Full (7)'];keys=['age_only','age_sex','mode_clean','full'];x=np.arange(4)
dv=[nf['models'][k]['derivation_auroc'] for k in keys];ev=[nf['models'][k]['unweighted']['auroc'] for k in keys]
a.scatter(x-.09,dv,marker='o',color='#0072B2',s=38,label='NHANES apparent',zorder=3);a.scatter(x+.09,ev,marker='s',color='#D55E00',s=38,label='NHIS unweighted',zorder=3)
a.set_xticks(x,names,rotation=18,ha='right');a.set_ylim(.74,.82);a.set_ylabel('AUROC');a.set_title('A  Nested models',loc='left',fontweight='bold');a.legend(loc='upper left',fontsize=8)
keys2=['age_sex','mode_clean','full'];labels=['Age + sex','Matched','Full (7)'];ys=[2,1,0]
for key,y in zip(keys2,ys):
    for field,offset,color,marker in [('auroc',.13,'#0072B2','o'),('auroc_w',-.13,'#D55E00','s')]:
        v=nf['paired_vs_age_only'][key][field];lo,hi=v['ci'];point=v['point']
        b.errorbar(point,y+offset,xerr=[[point-lo],[hi-point]],fmt=marker,color=color,capsize=2,markersize=5,linewidth=1.3)
b.axvline(0,color='#777777',linestyle='--',linewidth=.8);b.set_yticks(ys,labels);b.set_ylim(-.55,2.55);b.set_xlabel('ΔAUROC vs age alone (95% CI)');b.set_title('B  Paired differences',loc='left',fontweight='bold')
b.legend(handles=[Line2D([],[],marker='o',color='#0072B2',label='Unweighted'),Line2D([],[],marker='s',color='#D55E00',label='Survey-weighted')],loc='lower right',bbox_to_anchor=(1,1.03),ncol=2,fontsize=8)
for ext in ['.png','.pdf']:fig.savefig(plots/('Fig3_incremental_value_v2'+ext),dpi=300,bbox_inches='tight')
plt.close(fig)
dest=root/'深度审校_20261201/主文独立图'
for old,new in [('Fig2_discrimination_calibration_v2','Fig2_discrimination_calibration'),('Fig3_incremental_value_v2','Fig3_incremental_value')]:
    for ext in ['.png','.pdf']:shutil.copy2(plots/(old+ext),dest/(new+ext))
