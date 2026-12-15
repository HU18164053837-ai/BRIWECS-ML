from inputs import *
import os,sys
if os.environ.get('JPDP_PY_DEPS'):
    sys.path.append(os.environ['JPDP_PY_DEPS'])
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

F=ROOT/'figures'
F.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'Arial','font.size':8,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'ps.fonttype':42})
colors=['#0072B2','#D55E00','#009E73','#AA4499']
names={'Later':'Temporal holdout','RHH':'Spatial holdout (RHH)','Original':'Development'}
labels={'baseline':'Baseline','T_last':'Latest severity','T_partial':'Partial AUDPC','T_normalized':'Time-normalized AUDPC'}
def read(f): return pd.read_csv(R/f)
def show(fig,num):
    for ext in ('pdf','png','tiff','eps'):
        kwargs={'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tiff' else {}
        fig.savefig(F/f'Figure_{num}.{ext}',dpi=600,**kwargs)
    plt.close(fig)
def layout(r,c,h): return plt.subplots(r,c,figsize=(174/25.4,h),layout='constrained')

fig,(ax,az)=layout(1,2,3.15)
for j,(key,label) in enumerate(names.items()):
    d=b[b.domain.eq(key)].groupby(['Location','Year']).size().reset_index(name='n')
    ax.scatter(d.Year,d.Location,s=d.n/9,label=label,color=colors[j],edgecolor='white',lw=.6)
ax.set(title='a  German trial network',xlabel='Crop year',xticks=sorted(b.Year.unique()))
ax.legend(frameon=False,fontsize=7)
v=visits.merge(w.reset_index(drop=True)[['plot_id','year']],on='plot_id',validate='many_to_one')
v['date']=pd.to_datetime(v.date)
v['elapsed']=(v.date-v.groupby('plot_id').date.transform('min')).dt.days
for year,g in v.groupby('year'):
    days=sorted(g.elapsed.unique())
    az.hlines(year,0,max(days),color='.78')
    az.scatter(days,[year]*len(days),c=colors[0],s=18)
az.axvline(18,color=colors[1],ls='--',lw=1,label='18-day cutoff')
az.set(title='b  US assessment schedule',xlabel='Days after first observed assessment',yticks=sorted(v.year.unique()))
az.legend(frameon=False)
show(fig,1)

c=read('Bootstrap_CI_Summary.csv')
e=read('Error_Decomposition_All.csv')
fig,axs=layout(1,2,3.1)
for a,scopes,title in zip(axs,[['Later','RHH'],['LOSYO','LOLO','LOYO']],['a  Held-out domains','b  Grouped cross-validation']):
    for pos,design in enumerate(scopes):
        for j,algo in enumerate(['Ridge','CatBoost']):
            z=c[(c.design==design)&(c.algorithm==algo)&c.env.eq('All')].iloc[0]
            for k,(value,lo,hi) in enumerate([('pooled','plot_low','plot_high'),('macro','cluster_low','cluster_high')]):
                y=pos+(j-.5)*.30+(k-.5)*.12
                a.hlines(y,z[lo],z[hi],color=colors[j],lw=.9)
                a.scatter(z[value],y,facecolor=colors[j] if not k else 'white',edgecolor=colors[j],s=23,zorder=3)
                if title.startswith('a'):
                    a.annotate(f'{z[value]:+.2f}',(z[value],y),xytext=(3,3),textcoords='offset points',fontsize=6)
    a.axvline(0,color='.5',lw=.7)
    a.set(title=title,yticks=range(len(scopes)),yticklabels=[names.get(i,i) for i in scopes],xlabel='MAE gain (dt/ha)')
    a.invert_yaxis()
fig.legend(handles=[plt.Line2D([],[],marker='o',color=col,linestyle='',label=label,markerfacecolor=face)
                    for col,face,label in [(colors[0],colors[0],'Ridge'),(colors[1],colors[1],'CatBoost'),('.3','.3','Pooled'),('.3','white','Equal site-year')]],loc='outside lower center',ncol=4,frameon=False)
show(fig,2)

h=read('TableS4_Matched_Heading_Ridge_and_CatBoost.csv')
fig,axs=layout(2,2,4.9)
for a,((design,algo),label) in zip(axs.flat,[(('Later','Ridge'),'a'),(('Later','CatBoost'),'b'),(('RHH','Ridge'),'c'),(('RHH','CatBoost'),'d')]):
    z=h[h.design.eq(design)&h.algorithm.eq(algo)].sort_values('model')
    for j,(v,lo,hi) in enumerate([('pooled','plot_low','plot_high'),('macro','cluster_low','cluster_high')]):
        xx=np.arange(len(z))+(j-.5)*.18
        a.vlines(xx,z[lo],z[hi],color=colors[j],lw=1)
        a.scatter(xx,z[v],color=colors[j],s=20,label=['Pooled','Equal site-year'][j])
    a.set(title=f'{label}  {names[design]} · {algo}',xticks=range(len(z)),xticklabels=z.model,ylabel='MAE (dt/ha)')
axs[0,0].legend(frameon=False)
show(fig,3)

fig,axs=layout(1,2,2.9)
for a,algo,label in zip(axs,['Ridge','CatBoost'],'ab'):
    z=e[e.design.eq('WSU')&e.algorithm.eq(algo)].copy()
    years=sorted(z.env.unique())
    for j,(model,name) in enumerate(list(labels.items())[1:]):
        rows=z[z.representation.eq(model)].set_index('env').loc[years]
        a.scatter(np.arange(len(years))+(j-.75)*.10,rows.gain_mae,label=name,color=colors[j],s=23)
    a.axhline(0,color='.4',lw=.65)
    a.set(title=f'{label}  {algo}',xticks=range(len(years)),xticklabels=years,xlabel='Held-out trial year',ylabel='MAE gain (bu/ac)')
fig.legend(*axs[0].get_legend_handles_labels(),loc='outside lower center',ncol=3,frameon=False)
show(fig,4)

t_file='Table3_Relative_Yield_Sensitivity.csv'
t=read(t_file if (R/t_file).exists() else t_file.replace('.csv','_PARTIAL.csv'))
f=read('Failure_Case_Diagnostics.csv')
sel=[('Later','CatBoost','M1','All'),('WSU','Ridge','T_partial','2023'),('WSU','CatBoost','T_partial','2023')]
fig,axs=layout(3,1,6.7)
case_names=['Temporal holdout · CatBoost','WSU 2023 · Ridge','WSU 2023 · CatBoost']
aa,ab,ac=axs
for i,(design,algo,rep,env) in enumerate(sel):
    z=e[(e.design==design)&(e.algorithm==algo)&(e.representation==rep)&(e.env==env)&e.aggregation.eq('global_distribution')].iloc[0]
    scale=abs(z.delta_mbe_squared)+abs(z.delta_variance)
    rr=e[(e.design==design)&(e.algorithm==algo)&(e.representation==rep)&e.env.eq('All')&
         e.aggregation.eq('equal_site_year_within_environment')] if design!='WSU' else pd.DataFrame()
    rho=rr.iloc[0].gain_rho if len(rr) else z.gain_rho
    for j,(val,name) in enumerate([(z.delta_mbe_squared,'Squared bias'),(z.delta_variance,'Error variance')]):
        aa.barh(i+(j-.5)*.26,val/scale,height=.22,color=colors[j],label=name if i==0 else None)
    aa.annotate(f'Δρ {rho:+.2f}',(.99,i),xycoords=('axes fraction','data'),ha='right',fontsize=7)
    q=t[(t.design==design)&(t.algorithm==algo)&(t.representation==rep)&(t.env==env)].iloc[0]
    for j,(value,name) in enumerate([(q.pooled_gain_mae_fixed,'Absolute'),(q.pooled_gain_mae_relative,'Centred')]):
        ab.scatter(value,i+(j-.5)*.19,color=colors[j],s=22,label=name if i==0 else None)
    q=f[(f.design==design)&(f.algorithm==algo)&(f.representation==rep)].iloc[0]
    ac.scatter(q.ks_statistic,i,color=colors[0],s=22)
    ac.annotate(f'Prediction shift {q.prediction_shift_mean:+.1f}',(q.ks_statistic,i),xytext=(5,0),textcoords='offset points',va='center')
for a,title,xlabel in zip(axs,['a  Error components and within-environment rank gain','b  Observed yield target sensitivity','c  Disease-feature distribution shift'],
                           ['Share of absolute component changes','Pooled MAE gain (Germany: dt/ha; US: bu/ac)','Two-sample KS statistic']):
    a.set(title=title,yticks=range(3),yticklabels=case_names,xlabel=xlabel)
    a.invert_yaxis()
aa.axvline(0,color='.5',lw=.6)
ab.axvline(0,color='.5',lw=.6)
ac.set_xlim(0,1)
aa.set_xlim(-1.08,.61)
aa.legend(frameon=False,loc='lower center',bbox_to_anchor=(.55,-.51),ncol=2)
ab.legend(frameon=False,loc='lower left')
show(fig,5)
