import os,sys,json
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[key]='1'
from pathlib import Path
root=Path(__file__).resolve().parents[1];J=root.parent/'JPDP'
sys.dont_write_bytecode=True;sys.path.insert(0,str(J/'scripts'))
from inputs import b,w,visits,folds,p1,p2,paired,D
import numpy as np,pandas as pd
from catboost import CatBoostRegressor
from sklearn.ensemble import RandomForestRegressor
from scipy.optimize import minimize_scalar
from scipy.linalg import qr
out=root/'results';cache=root/'predictions';cache.mkdir(exist_ok=True)
weather=['P_sum','T_mean','Tmax_mean','VPD_mean']
wx=pd.read_csv(out/'SiteYear_Weather_Summary.csv').query("window=='core'").set_index('env')
b[weather]=wx.loc[b.env,weather].values
params=json.loads((D/'model_config.json').read_text())['models']['CatBoost']
heading=pd.read_csv(J/'results/Heading_Predictions.csv')
us={'T_last':'latest_severity','T_partial':'partial_AUDPC','T_normalized':'normalized_AUDPC'}
assert len(w)==767 and len(b)==12360
def check_visits():
 for pid,v in visits.groupby('plot_id'):
  v=v.sort_values('date');days=(pd.to_datetime(v.date)-pd.to_datetime(v.date).min()).dt.days
  s=v.severity[days<=18].to_numpy();x=days[days<=18].to_numpy()
  area=np.trapezoid(s,x)
  np.testing.assert_allclose([s[-1],area,area/x[-1]],w.loc[pid,list(us.values())].to_numpy(float),rtol=0,atol=1e-9)
def features(df,cols):
 df=df.copy()
 for col in cols:
  g=df.groupby('env')[col]
  df[col+'_within_z']=((df[col]-g.transform('mean'))/g.transform('std').replace(0,np.nan)).fillna(0)
  df[col+'_within_rank']=g.rank(method='average')/(1+g.transform('size'))
 return df
def mix(A,Z,y,cat,manage,nums):
 # Profile REML with V/sigma^2=I+lambda*ZZ', Z is cultivar incidence.
 X=pd.get_dummies(A[[manage]],dtype=float)
 T=pd.get_dummies(Z[[manage]],dtype=float).reindex(columns=X.columns,fill_value=0)
 X=np.column_stack([X,A[nums]]);T=np.column_stack([T,Z[nums]])
 _,r,p=qr(X,mode='economic',pivoting=True);p=p[:np.linalg.matrix_rank(r)]
 X=X[:,p];T=T[:,p]
 ids,levels=pd.factorize(A[cat]);n=np.bincount(ids);m=len(n)
 W=np.column_stack([X,y]);S=W.T@W
 B=np.column_stack([np.bincount(ids,weights=v,minlength=m) for v in W.T])
 dof=len(y)-len(p)
 def calc(l):
  V=S-B.T@(B*(l/(1+l*n))[:,None]);C=V[:-1,:-1];v=V[:-1,-1]
  beta=np.linalg.solve(C,v)
  return np.log1p(l*n).sum()+np.linalg.slogdet(C)[1]+dof*np.log((V[-1,-1]-v@beta)/dof),beta
 res=minimize_scalar(lambda x:calc(np.exp(x))[0],bounds=(-18,15),method='bounded')
 l=np.exp(res.x) if res.fun<calc(0)[0] else 0
 beta=calc(l)[1];blup=pd.Series(l/(1+l*n)*(B[:,-1]-B[:,:-1]@beta),index=levels)
 return T@beta+Z[cat].map(blup).fillna(0).values,res.success,l
def fit(A,Z,y,cats,fields,algo):
 A=A[cats+fields].copy();Z=Z[cats+fields].copy()
 assert not A.isna().any().any() and not Z.isna().any().any()
 for col in fields:
  if col in weather or algo in ['Ridge','LMM']:
   mu=A[col].mean();sd=A[col].std() or 1.
   A[col]=(A[col]-mu)/sd;Z[col]=(Z[col]-mu)/sd
 if algo=='CatBoost':
  model=CatBoostRegressor(**params);model.fit(A,y,cat_features=cats)
  return model.predict(Z),True,None
 if algo=='LMM':return mix(A,Z,y,*cats,fields)
 X=pd.get_dummies(A[cats].astype(str),dtype=float)
 T=pd.get_dummies(Z[cats].astype(str),dtype=float).reindex(columns=X.columns,fill_value=0)
 X=np.column_stack([X,A[fields]]);T=np.column_stack([T,Z[fields]])
 if algo=='Ridge':
  X=np.c_[np.ones(len(X)),X];T=np.c_[np.ones(len(T)),T];pen=10*np.eye(X.shape[1]);pen[0,0]=0
  return T@np.linalg.solve(X.T@X+pen,X.T@y),True,None
 m=RandomForestRegressor(n_estimators=300,max_depth=12,min_samples_leaf=5,n_jobs=7,random_state=42)
 return m.fit(X,y).predict(T),True,None
def run(algo,stage):
 audit=[];errors=[]
 for design,fold,data,tr,te,k1,k2 in folds():
  usa=design=='WSU';cats=['cultivar_id','management_id'] if usa else ['BRISONr','Treatment']
  target='grain_yield_original' if usa else 'Seedyield'
  for base,extra in [('M0',[])]+([] if usa else [('MW0',weather)]+([('M2',['BBCH59'])] if design in ['Later','RHH'] else [])):
   if stage=='verify' and base=='MW0':continue
   path=cache/f'{algo}_{design}_{fold}_{base}.csv'
   if stage=='all' and path.exists():continue
   mask=data.BBCH59.notna() if base=='M2' else pd.Series(True,index=data.index)
   reps=us if usa else {'M1':'disease'}
   cols=['env']+cats+extra+list(reps.values())
   A=features(data.loc[tr&mask,cols],reps.values());Z=features(data.loc[te&mask,cols],reps.values())
   assert not set(A.env)&set(Z.env) and not set(A.index)&set(Z.index)
   pred=pd.DataFrame(dict(unit=Z.index,env=Z.env,fold=fold,design=design,baseline=base,algorithm=algo))
   tasks=[('base',extra)]+[(k+'_'+mode,extra+[v if mode=='raw' else v+'_'+mode]) for k,v in reps.items() for mode in (['raw'] if stage=='verify' else ['raw','within_z','within_rank'])]
   for name,fields in tasks:
    val,ok,l=fit(A,Z,data.loc[A.index,target].values,cats,fields,algo)
    assert np.isfinite(val).all()
    pred[name]=val;audit.append([design,fold,base,name,len(A),len(Z),ok,l])
   pred['observed']=data.loc[Z.index,target]
   if algo in ['Ridge','CatBoost'] and base!='MW0':
    if base=='M2':old=heading[(heading.design==design)&(heading.algorithm==algo)]
    else:
     df=p2 if usa or algo=='CatBoost' else p1
     old=df[(df.split==(k2 if usa or algo=='CatBoost' else k1))&(df.algorithm==algo)]
    for k in ['base']+list(reps):
     label=('baseline' if usa else base) if k=='base' else ('M3' if base=='M2' else k)
     z=old[old.model==label].set_index('unit');assert len(z)==len(Z) and set(z.index)==set(Z.index)
     z=z.loc[Z.index];np.testing.assert_allclose(z.observed,pred.observed,atol=1e-10,rtol=0)
     diff=abs(z.predicted-pred[k if k=='base' else k+'_raw']).max()
     errors.append([design,fold,base,label,len(z),diff])
   if stage=='all':pred.to_csv(path,index=False)
   print(algo,design,fold,base,max([x[-1] for x in errors] or [0]),flush=True)
 pd.DataFrame(audit,columns='design fold baseline model n_train n_test converged variance_ratio'.split()).to_csv(root/f'audit/{algo}_{stage}_fits.csv',index=False)
 if errors:pd.DataFrame(errors,columns='design fold baseline model n max_abs_error'.split()).to_csv(root/f'audit/{algo}_{stage}_replay.csv',index=False)
if __name__=='__main__':
 if sys.argv[1]=='Ridge':check_visits()
 run(*sys.argv[1:])
