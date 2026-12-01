from pathlib import Path
import os,json
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[k]='1'
import numpy as np,pandas as pd,statsmodels.api as sm
from scipy.stats import t
from sklearn.metrics import roc_auc_score
root=Path(__file__).parent
d=pd.read_csv(root/'analysis/output/nhanes_derivation.csv');d=d[d.cc_pred==True].reset_index(drop=True)
e=pd.read_csv(root/'analysis/output/nhis_external.csv');e=e[e.cc_pred==True].reset_index(drop=True)
preds={'age':['age'],'full':['age','male','smoke_former','smoke_current','obesity','hypertension','diabetes','dyslipidemia']}
out={}
for name,cols in preds.items():
    f=sm.GLM(d.amd_self,sm.add_constant(d[cols].astype(float),has_constant='add'),family=sm.families.Binomial()).fit()
    lp=np.asarray(sm.add_constant(e[cols].astype(float),has_constant='add'))@np.asarray(f.params)
    ix=np.argsort(lp,kind='stable');s=lp[ix];y=e.amd_self.to_numpy()[ix];w=e.weight.to_numpy()[ix]/2
    strata=(e.survey_year.astype(str)+'_'+e.stratum.astype(str)).to_numpy()[ix];psu=e.psu.to_numpy()[ix]
    cuts=np.r_[np.flatnonzero(np.diff(s))+1,len(s)]
    def weighted_auc(ww,tie=True):
        cp=np.cumsum(ww*(y==1));cn=np.cumsum(ww*(y==0))
        if tie:
            pos=cp[cuts-1];neg=cn[cuts-1];prevpos=np.r_[0,pos[:-1]];prevneg=np.r_[0,neg[:-1]]
            return np.sum((pos-prevpos)*(prevneg+.5*(neg-prevneg)))/(pos[-1]*neg[-1])
        return np.sum(ww*(y==1)*np.r_[0,cn[:-1]])/(cp[-1]*cn[-1])
    point=weighted_auc(w);oldpoint=weighted_auc(w,False)
    assert abs(point-roc_auc_score(y,s,sample_weight=w))<1e-11
    var=oldvar=0;units=0
    for stratum in np.unique(strata):
        mask=strata==stratum; ids=np.unique(psu[mask]);m=len(ids)
        for unit in ids:
            wr=w.copy();wr[mask]*=m/(m-1);wr[mask&(psu==unit)]=0
            a=weighted_auc(wr);b=weighted_auc(wr,False)
            var+=(m-1)/m*(a-point)**2;oldvar+=(m-1)/m*(b-oldpoint)**2;units+=1
    df=units-len(np.unique(strata));crit=t.ppf(.975,df)
    out[name]={'point':float(point),'jackknife_se':float(np.sqrt(var)),'ci95':[float(point-crit*np.sqrt(var)),float(point+crit*np.sqrt(var))],'legacy_point':float(oldpoint),'legacy_se':float(np.sqrt(oldvar)),'strata':int(len(np.unique(strata))),'psus':units,'df':int(df)}
(root/'深度审校_20261201/design_auc_tie_audit.json').write_text(json.dumps(out,indent=2),encoding='utf-8');print(json.dumps(out,indent=2))
