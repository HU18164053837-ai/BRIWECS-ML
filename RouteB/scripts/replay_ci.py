from models import *
from inputs import pair_specs
from frozen_analysis import bootstrap
import hashlib
rng=np.random.default_rng(42)
series=pd.concat([g.assign(design=d,algorithm=a,representation=m,env=g.env.astype(str)) for d,f,a,m,g in pair_specs()])
rows=[]
for (design,algo,rep),g in series.groupby(['design','algorithm','representation']):
 slices=list(g.groupby('env'))
 if design!='WSU':slices.insert(0,('All',g))
 for env,z in slices:rows.append(dict(design=design,algorithm=algo,representation=rep,env=env,**bootstrap(z,rng)))
cols=['pooled','macro','plot_low','plot_high','cluster_low','cluster_high']
log=[]
def compare(rows,file,keys):
 x=pd.DataFrame(rows).set_index(keys).sort_index()
 y=pd.read_csv(J/'summaries'/file).set_index(keys).sort_index()
 assert x.index.equals(y.index)
 for k in cols:
  np.testing.assert_allclose(x[k],y[k],rtol=0,atol=1e-9,equal_nan=True)
  log.append([file,k,len(y),abs(x[k]-y[k]).max()])
compare(rows,'Bootstrap_CI_Summary.csv',['design','algorithm','representation','env'])
rng=np.random.default_rng(42);rows=[]
for (d,a,m),g in heading.groupby(['design','algorithm','model']):
 rows.append(dict(design=d,algorithm=a,model=m,**bootstrap(g.assign(base=g.observed+abs(g.predicted-g.observed),disease=g.observed),rng)))
compare(rows,'TableS4_Matched_Heading_Ridge_and_CatBoost.csv',['design','algorithm','model'])
rows=[]
for (d,a),g in heading.groupby(['design','algorithm']):
 for base,added in [('M0','M1'),('M2','M3')]:
  rows.append(dict(design=d,algorithm=a,baseline=base,added=added,**bootstrap(paired(g.assign(split=d),base,added),rng)))
compare(rows,'Heading_Increments.csv',['design','algorithm','baseline','added'])
pd.DataFrame(log,columns=['file','metric','rows','max_abs_error']).to_csv(root/'audit/Frozen_Bootstrap_Verification.csv',index=False)
print(max(t[-1] for t in log))
