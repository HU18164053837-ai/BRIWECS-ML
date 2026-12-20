# Rebuild figures 2–6 and S1–S3. Figure 1 is unchanged from the baseline.
from dataB import *
import os
os.chdir(R)
for folder in ['figures','supplementary']:Path(folder).mkdir(exist_ok=True)
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as p,shutil
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
p.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#85919a','ytick.major.size':0,'pdf.fonttype':42,'font.family':'DejaVu Sans'})
C=['#0072B2','#D55E00','#009E73','#CC79A7'];M='os^D';ts=['Raw','Within z','Within rank'];aa=['Ridge','LMM','RF','CatBoost']

def save(i):

 for ext in ['pdf','png']:p.savefig(('figures/Figure_' if type(i)==int else 'supplementary/Fig_S')+str(i)+'.'+ext,dpi=600,bbox_inches='tight',pad_inches=.12)
 p.close()
def panel(ax,k):ax.text(0,1.035,'abcd'[k],transform=ax.transAxes,fontsize=14,weight='bold',va='bottom')
def key(f,labels,y=0,open2=False):
 f.legend([Line2D([],[],marker='o' if open2 or labels==['Germany','US'] else M[i],ls='',color=C[i],mfc='white' if i and open2 else C[i]) for i in range(len(labels))],labels,loc='upper center',bbox_to_anchor=(.52,y),ncol=len(labels),frameon=False,handletextpad=.3)
def dots(ax,k,labels,values,x,ci=None,step=4):
 panel(ax,k);y=np.arange(len(labels),dtype=float);y+=np.floor(y/step)*.65
 ax.set_yticks(y,labels);ax.invert_yaxis();ax.axvline(0,c='.6',lw=.85,zorder=0);ax.set_xlabel(x)
 for l in range(step,len(labels),step):ax.axhline(y[l]-.825,c='.87',lw=.65)
 for j,v in enumerate(np.array(values).T):
  yy=y+(j-(len(values[0])-1)/2)*.25
  if ci is not None:
   lo,hi=np.array(ci)[:,j,:].T;ax.hlines(yy,lo,hi,color=C[j],lw=1)
   for x1,y1,x2,x3 in zip(v,yy,lo,hi):
    pos=x1>=0;ax.annotate(fmt(x1),(max(0,x3) if pos else min(0,x2),y1),xytext=(4 if pos else -4,0),textcoords='offset points',ha='left' if pos else 'right',va='center',fontsize=6.8)
  ax.scatter(v,yy,s=23,marker='o' if ci!=None else M[j],edgecolor=C[j],facecolor='white' if ci!=None and j else C[j],zorder=3)
 if ci!=None:ax.margins(x=.26)
def labels(groups):return [g+'   '+a for g in groups for a in aa]
de='ΔMAE (dt/ha)'
f,axs=p.subplots(1,2,figsize=(10,6.7),gridspec_kw={'wspace':.58})
for k,bs in enumerate([B[:2],B[2:]]):
 rows=[get(b,a) for b in bs for a in range(4)]
 dots(axs[k],k,labels(['Temporal','RHH'] if not k else bs),[[r.delta_MAE,r.equal_delta_MAE] for r in rows],de,[[[r.plot_low,r.plot_high],[r.cluster_low,r.cluster_high]] for r in rows])
key(f,['Pooled','Equal site-year'],0,True);save(2)
f=p.figure(figsize=(9,9));gs=f.add_gridspec(2,2,height_ratios=[.72,1],hspace=.55,wspace=.56);ax=f.add_subplot(gs[0,:]);panel(ax,0)
for i,(m,u) in enumerate(zip(['P_sum','T_mean','Tmax_mean','VPD_mean','RH_mean'],['Rain (mm)','Mean T (°C)','Max T (°C)','VPD (kPa)','RH (pp)'])):
 v=[an(r,m) for r in ['Germany','US']];ax.text(-1.43,i,u,ha='right',va='center')
 for j,x in enumerate(v):
  y=i+j*.36-.18;z=x/max(map(abs,v));ax.plot([0,z],[y,y],color=C[j]);ax.scatter(z,y,c=C[j]);ax.text(z+(.08 if x>=0 else -.08),y,('+' if x>0 else '')+fmt(x),va='center',ha='right' if x<0 else 'left')
ax.axvline(0,c='.6',lw=.7);ax.set(xlim=(-1.4,1.4),ylim=(4.6,-.6));ax.axis('off');key(f,['Germany','US'],.613)
ax=f.add_subplot(gs[1,0]);dots(ax,1,['Temporal']+B[1:],[[get(b,a,3).delta_MAE for a in range(4)] for b in B],de,step=5)
ax=f.add_subplot(gs[1,1]);dots(ax,2,ts,[[get('Later',a,t,'MW0').delta_MAE for a in range(4)] for t in range(3)],de)
key(f,A);save(3)
f,axs=p.subplots(1,2,figsize=(9,5),sharex=True,gridspec_kw={'wspace':.48})
for k,b in enumerate(B[:2]):dots(axs[k],k,[a+'   '+t for a in aa for t in ts[:2]],[[H[b,a,t,j][1] for j in range(2)] for a in range(4) for t in range(2)],de,step=2)
h=read(J/'TableS4_Matched_Heading_Ridge_and_CatBoost.csv').pooled
key(f,['M0 → M1','M2 → M3'],-.025);f.text(.5,-.14,'CatBoost · fully matched temporal baseline MAE: '+fmt(h[0])+' → '+fmt(h[2])+' dt/ha',ha='center');save(4)
f,axs=p.subplots(1,2,figsize=(9,8),sharex=True,gridspec_kw={'wspace':.52})
for k,ax in enumerate(axs):
 dots(ax,k,labels(Y),[[get(b,a,t if k else 0,r=None if k else U[t]).delta_MAE for t in range(3)] for b in Y for a in range(4)],'ΔMAE (bu/ac)')
 ax.legend([Line2D([],[],marker=M[i],ls='',color=C[i]) for i in range(3)],ts if k else ['Latest severity','Partial AUDPC','Time-normalized partial AUDPC'],loc='upper left',bbox_to_anchor=(0,-.11),frameon=False)
save(5)
f=p.figure(figsize=(10,11));gs=f.add_gridspec(2,2,height_ratios=[2.4,1],wspace=.12,hspace=.28)
rows=[[get(b,a,t,m) for t in range(3)] for b,m in [('Later','M0'),('Later','M2'),('RHH','M0'),('2023','M0'),('2024','M0')] for a in range(4)]
for k,col in enumerate(['delta_MAE','mean_shift']):
 ax=f.add_subplot(gs[0,k],sharey=left if k else None)
 if not k:left=ax
 dots(ax,k,labels(['DE time M0','DE time M2','RHH M0','US 2023','US 2024']),[[r[col] for r in rr] for rr in rows],['ΔMAE','Mean shift'][k]+' (DE: dt/ha, US: bu/ac)')
 if k:ax.tick_params(labelleft=False)
left.yaxis.set_inverted(True)
assert np.allclose(left.get_ylim(),ax.get_ylim()) and not ax.get_yticklabels()
key(f,ts,.955)
ax=f.add_subplot(gs[1,:]);panel(ax,2)
rr=[rows[i][j] for i in [2,3,12,13,14,15] for j in [0,1]]
x=np.arange(12)+np.arange(12)//2*.6
for j,col in enumerate(['delta_MBE2','delta_Var']):ax.bar(x+(j-.5)*.37,[r[col] for r in rr],.36,color=C[j],label=['Squared bias','Error variance'][j])
ax.set_xticks(x,['Raw','z']*6);ax.spines['left'].set_visible(True);ax.tick_params(axis='y',length=3);ax.axhline(0,c='.4',lw=.7);ax.set_ylabel('MSE gain (squared units)')
for i,l in enumerate(['DE RF','DE CatBoost']+['US '+a for a in aa]):ax.text(x[2*i]+.5,-.16,l,ha='center',transform=ax.get_xaxis_transform())
ax.legend(loc='upper center',bbox_to_anchor=(.5,-.26),frameon=False,ncol=2);save(6)
f,axs=p.subplots(1,2,figsize=(9,4),gridspec_kw={'wspace':.38})
s=read(J/'TableS1_SiteYear_Summary.csv').drop_duplicates('env').set_index('env')
for k,ax in enumerate(axs):
 panel(ax,k)
 for i,b in enumerate(['Original','Later','RHH'] if not k else Y):
  q=W[W.domain==b] if not k else W[W.env==b]
  ax.errorbar(q.zero*100,q.mean_yield,s.loc[q.env].yield_sd,fmt=M[i],color=C[i],label=b,capsize=2)
 ax.set(xlabel='Zero scores (%)',ylabel='Yield ('+('bu/ac' if k else 'dt/ha')+')');ax.legend(ncol=2,loc='upper center',bbox_to_anchor=(.5,-.22),frameon=False)
save('1')
f,axs=p.subplots(1,2,figsize=(9,4),gridspec_kw={'wspace':.38})
for k,ax in enumerate(axs):
 panel(ax,k);q=N[(N.design=='WSU')==bool(k)]
 for i,(a,g) in enumerate(q.groupby('algorithm')):ax.scatter(g.pooled_gain_mae_fixed,g.pooled_gain_mae_nested,color=C[i],marker=M[i])
 lo=min(ax.get_xlim()+ax.get_ylim());hi=max(ax.get_xlim()+ax.get_ylim());ax.plot([lo,hi],[lo,hi],'--',color='.6',zorder=0);ax.set(xlabel='Fixed ΔMAE',ylabel='Nested ΔMAE',xlim=(lo,hi),ylim=(lo,hi))
key(f,['CatBoost','Ridge'],-.08);save('2')
f,axs=p.subplots(1,2,figsize=(8,8),gridspec_kw={'wspace':.55})
for k,ax in enumerate(axs):
 panel(ax,k);z=np.array([[get(b,a,t,['M0','MW0'][k]).delta_MAE for t in range(3)] for b in B for a in range(4)])
 ax.imshow(z,cmap=LinearSegmentedColormap.from_list('div',[C[1],'white',C[0]]),vmin=-8,vmax=8,aspect='auto');ax.set_yticks(range(20),labels(['Temporal']+B[1:]));ax.set_xticks(range(3),ts)
 for (i,j),v in np.ndenumerate(z):ax.text(j,i,fmt(v),ha='center',va='center',color='white' if abs(v)>5 else 'black')
 for i in range(4,20,4):ax.axhline(i-.5,c='.6',lw=.6)
save('3')
