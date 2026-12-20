# Local execution requires the five processed JPDP/data tables, model_config.json
# and JPDP/results/Heading_Predictions.csv. Never commit these private inputs.
# Run models.py MODEL all for Ridge, LMM, CatBoost and RandomForest, then this script.
from evaluate import *
algs=['Ridge','LMM','RandomForest','CatBoost']
for m in algs:compute(m)
def combine(name):return pd.concat([pd.read_csv(out/(m+name+'.csv')) for m in algs],ignore_index=True)
a=combine('_scores');c=combine('_weather_effect')
assert len(a)==288 and len(c)==20
assert a.groupby(['design','baseline','representation','transform','env']).size().eq(4).all()
def save(z,name):z.to_csv(out/(name+'.csv'),index=False)
save(pd.concat([a,c]),'FourModel_Benchmark_Summary')
save(pd.concat([c,a[a.baseline=='MW0']]),'Weather_Baseline_Comparison')
save(a[a.baseline=='M0'],'LeakageFree_Mitigation_Comparison')
save(a[a.baseline=='M2'],'Heading_Mitigation_Comparison')
r=root;o=out
for name in ['FourModel_Benchmark_Summary','Weather_Baseline_Comparison','Heading_Mitigation_Comparison','LeakageFree_Mitigation_Comparison']:
 f=o/(name+'.csv');d=pd.read_csv(f,float_precision='round_trip')
 d['rank_env_n']=d.site_years-((d.algorithm=='RandomForest')&(d.design=='LOSYO')&((d.baseline=='MW0')|(d.representation=='Weather'))).astype(int)
 for p in ['','equal_']:np.testing.assert_allclose(d[p+'delta_MSE'],d[p+'delta_MBE2']+d[p+'delta_Var'],atol=1e-9,rtol=0)
 d.to_csv(f,index=False)

A=algs;B=['Later','RHH'];T=['raw','within_z','within_rank'];R=root;read=pd.read_csv
def pred(b,a,m):return read(R/f'predictions/{A[a]}_{b}_{b}_{m}.csv',float_precision='round_trip').set_index('unit')
H={}
for b in B[:2]:
 for a in range(4):
  h=pred(b,a,'M2');q=pred(b,a,'M0').loc[h.index];assert q.observed.equals(h.observed)
  for t in range(3):
   for j,g in enumerate([q,h]):
    u=(g.base-g.observed).abs();v=u-(g['M1_'+T[t]]-g.observed).abs()
    H[b,a,t,j]=[u.mean(),v.mean(),v.groupby(g.env).mean().mean()]

pd.DataFrame([[b,A[a],T[t],['M0','M2'][j],*v] for (b,a,t,j),v in H.items()],columns='design algorithm transform baseline base_MAE delta_MAE equal_delta_MAE'.split()).to_csv(root/'results/Heading_Common_Test_Summary.csv',index=False)
