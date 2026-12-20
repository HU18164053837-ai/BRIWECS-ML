# Run with Python, pandas and numpy. No private records or fitting required.
from dataB import *
assert len(D)==308 and len(W)==25 and len(X)==24 and len(H)==48
assert not D.duplicated(['algorithm','design','baseline','representation','transform','env']).any()
for prefix in ['', 'equal_']:
 np.testing.assert_allclose(D[prefix+'delta_MSE'],D[prefix+'delta_MBE2']+D[prefix+'delta_Var'],atol=1e-8)
 np.testing.assert_allclose(D[prefix+'delta_MAE'],D[prefix+'base_MAE']-D[prefix+'added_MAE'],atol=1e-8)
np.testing.assert_allclose(D.delta_MBE2,-2*D.base_MBE*D.mean_shift-D.mean_shift**2,atol=1e-8)
np.testing.assert_allclose(X.difference,X.target-X.reference,atol=1e-9)
for b in B[:2]:
 for i in range(4):
  for j in range(3):
   r=get(b,i,j,'M2')
   np.testing.assert_allclose(H[b,i,j,1],[r.base_MAE,r.delta_MAE,r.equal_delta_MAE])
for y in Y:
 for i in range(4):
  for j in [1,2]:
   np.testing.assert_allclose(get(y,i,j).delta_MAE,get(y,i,j,r=U[2]).delta_MAE,atol=1e-7)
for name,rows in [('Heading_Mitigation_Comparison',D.baseline=='M2'),('LeakageFree_Mitigation_Comparison',(D.baseline=='M0')&(D.representation!='Weather')),('Weather_Baseline_Comparison',(D.baseline=='MW0')|(D.representation=='Weather'))]:
 pd.testing.assert_frame_equal(read(R/('results/'+name+'.csv')).sort_values(list(D)).reset_index(drop=True),D[rows].sort_values(list(D)).reset_index(drop=True))
print('PASS: 308 contrasts, 48 matched summaries, 25 environments, 24 weather contrasts')
