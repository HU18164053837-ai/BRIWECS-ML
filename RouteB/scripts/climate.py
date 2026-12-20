from pathlib import Path
import pandas as pd,numpy as np,json,hashlib
R=Path(__file__).resolve().parents[1];out=R/'results'
J=R.parent/'JPDP'
s=pd.read_csv(J/'summaries/TableS1_SiteYear_Summary.csv').query("design in ['LOSYO','WSU']").set_index('env')
dom=pd.read_csv(J/'data/BRIWECS_Expanded_Strict.csv').groupby('env').domain.first()
rows=[]
for f in sorted((R/'weather_raw').glob('*.json')):
 loc,yr=f.stem.split('_');us=loc=='PCFS';env=yr if us else f.stem
 j=json.loads(f.read_bytes());x=pd.DataFrame(j['properties']['parameter'])
 assert x.shape==(122,4) and x.RH2M.between(0,100).all() and x.PRECTOTCORR.min()>=0 and np.isfinite(x).all().all()
 x['VPD']=.6108*np.exp(17.27*x.T2M/(237.3+x.T2M))*(1-x.RH2M/100)
 for window,q in [('core',x.loc[yr+'0501':yr+'0715'] if us else x.loc[:yr+'0630']),('AprJul',x)]:
  assert len(q)==(122 if window=='AprJul' else 76 if us else 91)
  rows.append(dict(env=env,site=loc,year=yr,domain='US' if us else dom[env],window=window,start=q.index[0],end=q.index[-1],days=len(q),P_sum=q.PRECTOTCORR.sum(),T_mean=q.T2M.mean(),Tmax_mean=q.T2M_MAX.mean(),VPD_mean=q.VPD.mean(),RH_mean=q.RH2M.mean(),hot_days=(q.T2M_MAX>28).sum(),zero=s.loc[env].score_zero_fraction,mean_yield=s.loc[env].yield_mean,sha256=hashlib.sha256(f.read_bytes()).hexdigest()))
a=pd.DataFrame(rows);assert len(a)==50
a.to_csv(out/'SiteYear_Weather_Summary.csv',index=False)
r=[]
for name,t in a.groupby('window'):
 for k,u in [('Germany',t[t.domain.isin(['Later','Original'])]),('US',t[t.domain=='US'])]:
  mask=u.domain.eq('Later') if k=='Germany' else u.year.eq('2023')
  for c in ['P_sum','T_mean','Tmax_mean','VPD_mean','RH_mean','hot_days']:
   y=u[c];A=y[mask].mean();B=y[~mask].mean()
   r.append([name,k,c,A,B,A-B,y.corr(u.zero,method='spearman'),y.corr(u.mean_yield,method='spearman'),len(y)])
z=pd.DataFrame(r,columns='window region metric target reference difference rho_zero rho_yield n'.split())
z.to_csv(out/'Weather_Anomaly_Diagnostics.csv',index=False);print(z.tail(12).round(3))
