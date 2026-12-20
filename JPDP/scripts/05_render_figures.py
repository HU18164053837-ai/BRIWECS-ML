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
labels={'baseline':'Baseline','T_last':'Latest severity','T_partial':'Partial AUDPC','T_normalized':'Time-normalized partial AUDPC'}
def read(f): return pd.read_csv(R/f)
def show(fig,num):
    for ext in ('pdf','png','tiff','eps'):
        kwargs={'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tiff' else {}
        fig.savefig(F/f'Figure_{num}.{ext}',dpi=600,**kwargs)
    plt.close(fig)
plt.rcParams.update({'axes.unicode_minus':True,'axes.linewidth':.65,'axes.edgecolor':'#47545b',
 'xtick.major.width':.6,'ytick.major.width':.6,'text.color':'#18252d','axes.labelpad':5,
 'legend.frameon':False,'legend.handletextpad':.5,'legend.columnspacing':1.6})
def layout(r,c,h,left,bottom,top,ws=.31,hs=.44):
    fig,axs=plt.subplots(r,c,figsize=(174/25.4,h))
    fig.subplots_adjust(left=left,right=.976,bottom=bottom,top=top,wspace=ws,hspace=hs)
    for a,letter in zip(axs.flat,'abcd'):
        a.set_title(letter,loc='left',fontsize=13,fontweight='bold',pad=7)
        a.tick_params(length=3,pad=4)
    return fig,axs
def signed(value,n=2):
    return f'{value:+.{n}f}'.replace('-', '−')
def bottom(fig,a):
    handles,text=a.get_legend_handles_labels()
    fig.legend(handles,text,loc='lower center',bbox_to_anchor=(.52,.012),ncol=len(handles))
fig,(ax,az)=layout(1,2,3.27,.108,.286,.886,.40)
for j,(key,label) in enumerate(names.items()):
    d=b[b.domain.eq(key)].groupby(['Location','Year']).size().reset_index(name='n')
    ax.scatter(d.Year,d.Location,s=d.n/9,label=label,color=colors[j],edgecolor='white',lw=.6)
ax.set(xlabel='Crop year',ylabel='Trial site',xticks=sorted(b.Year.unique()),ylim=(-.42,5.42),xlim=(2014.65,2019.35))
handles=[plt.Line2D([],[],marker='o',ms=6,ls='',color=colors[k],label=names[key])
         for key,k in [('Original',2),('Later',0),('RHH',1)]]
v=visits.merge(w.reset_index(drop=True)[['plot_id','year']],on='plot_id',validate='many_to_one')
v['date']=pd.to_datetime(v.date)
v['elapsed']=(v.date-v.groupby('plot_id').date.transform('min')).dt.days
for year,g in v.groupby('year'):
    days=sorted(g.elapsed.unique())
    az.hlines(year,0,max(days),color='.78',zorder=0)
    az.scatter(days,[year]*len(days),c=colors[0],s=18)
az.axvline(18,color=colors[1],ls='--',lw=1,label='18-day cutoff')
az.set(xlabel='Days after first observed assessment',ylabel='Trial year',yticks=sorted(v.year.unique()),ylim=(2022.75,2026.25))
fig.legend(handles=handles+az.get_legend_handles_labels()[0],loc='lower center',bbox_to_anchor=(.5,.02),ncol=4,fontsize=7.6)
show(fig,1)

c=read('Bootstrap_CI_Summary.csv')
e=read('Error_Decomposition_All.csv')
fig,axs=layout(1,2,3.55,.161,.235,.895,.32)
for a,scopes in zip(axs,[['Later','RHH'],['LOSYO','LOLO','LOYO']]):
    for pos,design in enumerate(scopes):
        for j,algo in enumerate(['Ridge','CatBoost']):
            z=c[(c.design==design)&(c.algorithm==algo)&c.env.eq('All')].iloc[0]
            for k,(value,lo,hi) in enumerate([('pooled','plot_low','plot_high'),('macro','cluster_low','cluster_high')]):
                y=pos+(j-.5)*.37+(k-.5)*.17
                a.hlines(y,z[lo],z[hi],color=colors[j],lw=.9)
                a.scatter(z[value],y,facecolor=colors[j] if not k else 'white',edgecolor=colors[j],s=23,zorder=3)
                if a is axs[0]:
                    neg=z[value]<0
                    anchor=z[lo] if neg else z[hi]
                    a.annotate(signed(z[value]),(anchor,y),xytext=(-5 if neg else 5,0),
                               ha='right' if neg else 'left',va='center',textcoords='offset points',fontsize=7.6)
    a.axvline(0,color='.63',lw=.7,zorder=0)
    a.set(yticks=range(len(scopes)),yticklabels=[names.get(i,i).replace(' (RHH)','\n(RHH)').replace('Temporal holdout','Temporal\nholdout') for i in scopes],xlabel='MAE gain (dt/ha)',ylim=(-.4,len(scopes)-.6))
    if a is axs[0]:a.set(xlim=(-5.25,2.35),xticks=range(-5,3))
    a.invert_yaxis()
fig.legend(handles=[plt.Line2D([],[],marker='o',color=col,linestyle='',label=label,markerfacecolor=face)
                    for col,face,label in [(colors[0],colors[0],'Ridge'),(colors[1],colors[1],'CatBoost'),('.3','.3','Pooled'),('.3','white','Equal site-year')]],loc='lower center',bbox_to_anchor=(.53,.018),ncol=4,frameon=False)
show(fig,2)

h=read('TableS4_Matched_Heading_Ridge_and_CatBoost.csv')
fig,axs=layout(2,2,5.32,.097,.138,.931,.29,.45)
for a,((design,algo),label) in zip(axs.flat,[(('Later','Ridge'),'a'),(('Later','CatBoost'),'b'),(('RHH','Ridge'),'c'),(('RHH','CatBoost'),'d')]):
    z=h[h.design.eq(design)&h.algorithm.eq(algo)].sort_values('model')
    for j,(v,lo,hi) in enumerate([('pooled','plot_low','plot_high'),('macro','cluster_low','cluster_high')]):
        xx=np.arange(len(z))+(j-.5)*.18
        a.vlines(xx,z[lo],z[hi],color=colors[j],lw=1)
        a.scatter(xx,z[v],color=colors[j],s=20,label=['Pooled','Equal site-year'][j])
    limits=(7,29) if design=='Later' else (6.5,12.5)
    assert z[['plot_low','cluster_low']].min().min()>=limits[0] and z[['plot_high','cluster_high']].max().max()<=limits[1]
    a.set(xticks=range(len(z)),xticklabels=z.model,ylabel='MAE (dt/ha)',ylim=limits,xlim=(-.46,4.46),
          yticks=[8,12,16,20,24,28] if design=='Later' else range(7,13))
bottom(fig,axs[0,0])
show(fig,3)

fig,axs=layout(1,2,3.15,.102,.266,.885,.29)
for a,algo,label in zip(axs,['Ridge','CatBoost'],'ab'):
    z=e[e.design.eq('WSU')&e.algorithm.eq(algo)].copy()
    years=sorted(z.env.unique())
    for j,(model,name) in enumerate(list(labels.items())[1:]):
        rows=z[z.representation.eq(model)].set_index('env').loc[years]
        a.scatter(np.arange(len(years))+(j-1)*.126,rows.gain_mae,label=name,color=colors[j],s=23)
    a.axhline(0,color='.4',lw=.65)
    a.set(xticks=range(len(years)),xticklabels=years,xlabel='Held-out trial year',ylabel='MAE gain (bu/ac)',ylim=(-11,5),yticks=range(-10,5,2),xlim=(-.43,3.43))
    assert z.gain_mae.between(-11,5).all()
bottom(fig,axs[0])
show(fig,4)

t_file='Table3_Relative_Yield_Sensitivity.csv'
t=read(t_file if (R/t_file).exists() else t_file.replace('.csv','_PARTIAL.csv'))
f=read('Failure_Case_Diagnostics.csv')
sel=[('Later','CatBoost','M1','All'),('WSU','Ridge','T_partial','2023'),('WSU','CatBoost','T_partial','2023')]
fig,axs=layout(3,1,7.45,.271,.083,.936,hs=.84)
case_names=['Germany (temporal) · CatBoost','WSU 2023 · Ridge','WSU 2023 · CatBoost']
aa,ab,ac=axs
for i,(design,algo,rep,env) in enumerate(sel):
    z=e[(e.design==design)&(e.algorithm==algo)&(e.representation==rep)&(e.env==env)&e.aggregation.eq('global_distribution')].iloc[0]
    scale=abs(z.delta_mbe_squared)+abs(z.delta_variance)
    rr=e[(e.design==design)&(e.algorithm==algo)&(e.representation==rep)&e.env.eq('All')&
         e.aggregation.eq('equal_site_year_within_environment')] if design!='WSU' else pd.DataFrame()
    rho=rr.iloc[0].gain_rho if len(rr) else z.gain_rho
    for j,(val,name) in enumerate([(z.delta_mbe_squared,'Squared bias'),(z.delta_variance,'Error variance')]):
        aa.barh(i+(j-.5)*.26,val/scale,zorder=2,height=.22,color=colors[j],label=name if i==0 else None)
    aa.text(.985,i,'Δρ = '+signed(rho),transform=aa.get_yaxis_transform(),ha='right',va='center',fontsize=8)
    q=t[(t.design==design)&(t.algorithm==algo)&(t.representation==rep)&(t.env==env)].iloc[0]
    ab.hlines(i,q.pooled_gain_mae_fixed,q.pooled_gain_mae_relative,color='#a5afb6',lw=1,zorder=1)
    for j,(value,name) in enumerate([(q.pooled_gain_mae_fixed,'Absolute'),(q.pooled_gain_mae_relative,'Centred')]):
        ab.scatter(value,i,color=colors[j],s=21,edgecolor='none',zorder=3,label=name if i==0 else None)
    q=f[(f.design==design)&(f.algorithm==algo)&(f.representation==rep)].iloc[0]
    ac.hlines(i,0,q.ks_statistic,color=colors[0],lw=1.1)
    ac.scatter(q.ks_statistic,i,color=colors[0],s=25,zorder=3)
    unit='dt/ha' if design=='Later' else 'bu/ac'
    ac.annotate('Mean shift: '+signed(q.prediction_shift_mean,1)+' '+unit,(q.ks_statistic,i),
                xytext=(7,0),textcoords='offset points',va='center',fontsize=8)
for a,xlabel in zip(axs,['Share of absolute component changes','Pooled MAE gain (Germany: dt/ha; US: bu/ac)','Two-sample KS statistic']):
    a.set(yticks=range(3),yticklabels=case_names,xlabel=xlabel,ylim=(2.44,-.44))
    a.tick_params(axis='y',length=0,pad=7)
for a in (aa,ab):
    a.axvline(0,color='.58',lw=.65,zorder=0)
    a.legend(loc='lower right',bbox_to_anchor=(1,1.03),borderaxespad=0,ncol=2)
ac.set_xlim(0,1)
aa.set_xlim(-1.06,.68)
ab.set(xlim=(-9.12,.75),xticks=[-8,-6,-4,-2,0])
show(fig,5)
