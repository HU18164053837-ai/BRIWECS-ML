from pathlib import Path
import numpy as np,pandas as pd,sys
from scipy.stats import spearmanr
root=Path(__file__).resolve().parents[1];out=root/'results';cache=root/'predictions'
def metrics(g,n):
 y=g.observed.to_numpy();a=g.base.to_numpy();z=g[n].to_numpy();b=a-y;d=z-y
 return [np.abs(b).mean(),np.abs(d).mean(),np.abs(b).mean()-np.abs(d).mean(),np.mean(b*b-d*d),b.mean()**2-d.mean()**2,b.var()-d.var(),(z-a).mean(),spearmanr(y,z).statistic-spearmanr(y,a).statistic,b.mean(),d.mean()]
names='base_MAE added_MAE delta_MAE delta_MSE delta_MBE2 delta_Var mean_shift delta_rho base_MBE added_MBE'.split()
def score(g,method,rep,mode,n):
 a=g.sort_values(['env','unit']);groups=[v for _,v in a.groupby('env')]
 within=np.array([metrics(v,n) for v in groups])
 vals=metrics(a,n);res=dict(zip(names,vals));res['global_delta_rho']=res.pop('delta_rho')
 res.update(dict(zip(['equal_'+k for k in names],np.nanmean(within,axis=0))))
 res.update(algorithm=method,design=a.design.iloc[0],baseline=a.baseline.iloc[0],representation=rep,transform=mode,env=a.env.iloc[0] if a.design.iloc[0]=='WSU' else 'All',n=len(a),site_years=len(groups))
 assert abs(res['delta_MSE']-res['delta_MBE2']-res['delta_Var'])<1e-8
 rng=np.random.default_rng(42)
 samples=[(abs(v.base-v.observed)-abs(v[n]-v.observed)).to_numpy() for v in groups]
 dist=sum(t[rng.integers(len(t),size=(1000,len(t)))].sum(1) for t in samples)/len(a)
 res['plot_low'],res['plot_high']=np.quantile(dist,[.025,.975])
 if len(groups)>1:
  m=within[:,2];res['cluster_low'],res['cluster_high']=np.quantile(m[rng.integers(len(m),size=(1000,len(m)))].mean(1),[.025,.975])
 return res
def compute(method):
 files=list(cache.glob(method+'_*.csv'));assert len(files)==74
 rows=[];climate=[]
 g=pd.concat([pd.read_csv(f,dtype={'env':str,'fold':str}) for f in files])
 g['test']=np.where(g.design=='WSU',g.env,'All')
 for (design,env,baseline),a in g.groupby(['design','test','baseline']):
  assert a.unit.is_unique
  for n in [k for k in a if k.startswith(('M1_','T_')) and a[k].notna().any()]:
   assert a[n].notna().all()
   rep,mode=n.split('_',1) if design!='WSU' else (n[:n.index('_',2)],n[n.index('_',2)+1:])
   rows.append(score(a,method,rep,mode,n))
  if baseline=='M0' and design!='WSU':
   v=g[(g.design==design)&(g.baseline=='MW0')].set_index('unit').loc[a.unit]
   np.testing.assert_array_equal(v.observed,a.observed)
   climate.append(score(a.assign(climate=v.base.values),method,'Weather','MW0','climate'))
 pd.DataFrame(rows).to_csv(out/(method+'_scores.csv'),index=False)
 pd.DataFrame(climate).to_csv(out/(method+'_weather_effect.csv'),index=False)
if __name__=='__main__':
 for m in sys.argv[1:]:
  compute(m);print(m,'complete',flush=True)
