from pathlib import Path
import os,json
for x in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[x]='1'
import numpy as np,pandas as pd,statsmodels.api as sm
from scipy.special import expit
from sklearn.metrics import roc_auc_score
root=Path(__file__).parent
dev=pd.read_csv(root/'analysis/output/nhanes_derivation.csv');dev=dev[dev.cc_pred==True].reset_index(drop=True)
ext=pd.read_csv(root/'analysis/output/nhis_external.csv');ext=ext[ext.cc_pred==True].reset_index(drop=True)
y=ext.amd_self.to_numpy();w=ext.weight.to_numpy()/2
models={'age_only':['age'],'age_sex':['age','male'],'mode_clean':['age','male','smoke_former','smoke_current','diabetes'],'full':['age','male','smoke_former','smoke_current','obesity','hypertension','diabetes','dyslipidemia']}
models.update({'smoking':['age','smoke_former','smoke_current'],'obesity':['age','obesity'],'hypertension':['age','hypertension'],'diabetes':['age','diabetes'],'high_cholesterol':['age','dyslipidemia']})
pred={}
for name,cols in models.items():
    fit=sm.GLM(dev.amd_self,sm.add_constant(dev[cols].astype(float),has_constant='add'),family=sm.families.Binomial()).fit()
    pred[name]=expit(np.asarray(sm.add_constant(ext[cols].astype(float),has_constant='add'))@np.asarray(fit.params))
def auc(y,p,w):
    o=np.argsort(p,kind='mergesort');p=p[o];y=y[o];w=w[o]; cuts=np.r_[np.flatnonzero(np.diff(p))+1,len(p)]; neg=np.cumsum(w*(y==0))[cuts-1];pos=np.cumsum(w*(y==1))[cuts-1]; neg0=np.r_[0,neg[:-1]];pos0=np.r_[0,pos[:-1]]
    return float(np.sum((pos-pos0)*(neg0+.5*(neg-neg0)))/(pos[-1]*neg[-1]))
for n in models:assert abs(auc(y,pred[n],w)-roc_auc_score(y,pred[n],sample_weight=w))<1e-11
point={n:auc(y,pred[n],w) for n in models}
rng=np.random.default_rng(20261028);b=1000;ds={n:np.empty(b) for n in models if n!='age_only'}
for i in range(b):
    ix=rng.choice(len(y),size=len(y),replace=True);base=auc(y[ix],pred['age_only'][ix],w[ix])
    for n in ds:ds[n][i]=auc(y[ix],pred[n][ix],w[ix])-base
res={'method':'paired 1000 individual bootstrap, identical resamples across models; weighted AUROC groups tied predictions','point_weighted_auroc':point,'point_delta_full_minus_age':point['full']-point['age_only'],'deltas':{n:{'point':point[n]-point['age_only'],'ci':np.percentile(x,[2.5,97.5]).tolist()} for n,x in ds.items()}}
(root/'深度审校_20261201/weighted_auc_tie_audit.json').write_text(json.dumps(res,indent=2),encoding='utf-8')
print(json.dumps(res,indent=2))
