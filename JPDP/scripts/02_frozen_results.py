from inputs import *
def ks_statistic(a,b):
    x=np.sort(a)
    y=np.sort(b)
    support=np.union1d(x,y)
    return np.max(abs(np.searchsorted(x,support,side='right')/len(x)
                      -np.searchsorted(y,support,side='right')/len(y)))

def describe(g,col):
    y=g[col]
    return dict(n=len(y),mean=y.mean(),sd=y.std(),median=y.median(),iqr=y.quantile(.75)-y.quantile(.25),
                zero_fraction=y.eq(0).mean(),q25=y.quantile(.25),q75=y.quantile(.75),maximum=y.max())

def overview():
    overview_rows=[]
    site_rows=[]
    for source,data,site,year,y,score in [
        ('BRIWECS',b,'Location','Year','Seedyield','disease'),
        ('WSU',w,None,'year','grain_yield_original','latest_severity')]:
        for k,g in [('All',data),*list(data.groupby('domain' if site else 'year'))]:
            overview_rows.append(dict(source=source,domain=k,n=len(g),sites=g[site].nunique() if site else 1,
                                      years=g[year].nunique(),site_years=g.env.nunique(),
                     **{'yield_'+k:v for k,v in describe(g,y).items()},
                     **{'score_'+k:v for k,v in describe(g,score).items()}))
    for design,fold,data,tr,te,*_ in folds():
        cats,y,score=(['cultivar_id','management_id'],'grain_yield_original','latest_severity') if design=='WSU' else (
                     ['BRISONr','Treatment'],'Seedyield','disease')
        for env,g in data[te].groupby('env'):
            row=dict(design=design,fold=fold,env=env,cultivars=g[cats[0]].nunique(),management_levels=g[cats[1]].nunique())
            for col in cats:
                row['known_'+col]=g[col].isin(data.loc[tr,col]).mean()
                unique=g[col].drop_duplicates()
                row['shared_categories_'+col]=unique.isin(data.loc[tr,col]).mean()
            for kind,col in [('yield',y),('score',score)]:
                row.update({kind+'_'+k:v for k,v in describe(g,col).items()})
            site_rows.append(row)
    for row in overview_rows:
        source=row['source']
        domain=row['domain']
        design='WSU' if source=='WSU' else domain
        matched=[x for x in site_rows if x['design']==design and (source!='WSU' or str(x['fold'])==str(domain))]
        if matched:
            for key in [k for k in matched[0] if k.startswith(('known_','shared_categories_'))]:
                row[key+'_site_year_equal']=np.mean([x[key] for x in matched])
    pd.DataFrame(overview_rows).to_csv(R/'Table1_Descriptive_Overview.csv',index=False)
    pd.DataFrame(site_rows).to_csv(R/'TableS1_SiteYear_Summary.csv',index=False)

def metrics(g):
    e0=g.base-g.observed
    e1=g.disease-g.observed
    mse=(e0**2).mean()-(e1**2).mean()
    bias=e0.mean()**2-e1.mean()**2
    variance=e0.var(ddof=0)-e1.var(ddof=0)
    np.testing.assert_allclose(mse,bias+variance,atol=1e-10)
    return dict(n=len(g),base_mae=abs(e0).mean(),disease_mae=abs(e1).mean(),gain_mae=abs(e0).mean()-abs(e1).mean(),
                base_mbe=e0.mean(),disease_mbe=e1.mean(),delta_mse=mse,delta_mbe_squared=bias,delta_variance=variance,
                gain_rho=g.observed.rank().corr(g.disease.rank())-g.observed.rank().corr(g.base.rank()))

def bootstrap(g,rng,B=1000):
    groups=[gain(x).to_numpy() for _,x in g.groupby('env')]
    means=np.array([x.mean() for x in groups])
    size=len(groups)
    plot=sum(samples[rng.integers(0,len(samples),size=(B,len(samples)))].sum(axis=1) for samples in groups)/len(g)
    interval=lambda x: np.quantile(x,[.025,.975])
    pl,pu=interval(plot)
    ml,mu=interval(means[rng.integers(0,size,size=(B,size))].mean(axis=1)) if size>1 else (np.nan,np.nan)
    return dict(pooled=gain(g).mean(),plot_low=pl,plot_high=pu,macro=means.mean(),cluster_low=ml,cluster_high=mu,
                env_min=means.min(),env_max=means.max(),site_years=size,draws=B,seed=42)

def frozen_results():
    items=[]
    for design,fold,algo,label,g in pair_specs():
        g=g.copy()
        g['env']=g.env.astype(str)
        g['cultivar']=(w.cultivar_id if design=='WSU' else b.BRISONr).loc[g.index].values
        items.append(g.assign(design=design,algorithm=algo,representation=label))
    data=pd.concat(items)
    rows=[]
    cis=[]
    rng=np.random.default_rng(42)
    for (design,algo,label),g in data.groupby(['design','algorithm','representation']):
        slices=list(g.groupby('env'))
        if design!='WSU':
            slices.insert(0,('All',g))
        for env,z in slices:
            common=dict(design=design,algorithm=algo,representation=label,env=env)
            ranks=z.groupby(['env','cultivar'])[['observed','base','disease']].mean()
            rows.append(dict(**common,aggregation='global_distribution',**metrics(z),cultivar_rho_gain=metrics(ranks)['gain_rho']))
            cis.append(dict(**common,**bootstrap(z,rng)))
            if env=='All':
                by_env=pd.DataFrame([metrics(s) for _,s in z.groupby('env')])
                by_env['cultivar_rho_gain']=[metrics(s)['gain_rho'] for _,s in ranks.groupby('env')]
                rows.append(dict(**common,aggregation='equal_site_year_within_environment',
                                 **by_env.mean().drop('n').to_dict(),n=len(z)))
                weighted=by_env.drop(columns='n').apply(lambda col:np.average(col[col.notna()], weights=by_env.loc[col.notna(),'n']) if col.notna().any() else np.nan)
                rows.append(dict(**common,aggregation='plot_weighted_within_environment',**weighted.to_dict(),n=len(z)))
    pd.DataFrame(rows).to_csv(R/'Error_Decomposition_All.csv',index=False)
    pd.DataFrame(cis).to_csv(R/'Bootstrap_CI_Summary.csv',index=False)
    return data

def diagnostics(data):
    output=[]
    for (design,algo,label),g in data.groupby(['design','algorithm','representation']):
        if design=='Later' and algo=='CatBoost':
            source=b
            a=b[b.domain.eq('Original')]
            cols=['BRISONr','Treatment']
            score='disease'
            y='Seedyield'
        elif design=='WSU':
            g=g[g.env.eq('2023')]
            source=w
            a=w[w.year.ne(2023)]
            cols=['cultivar_id','management_id']
            score={'T_last':'latest_severity','T_partial':'partial_AUDPC','T_normalized':'normalized_AUDPC'}[label]
            y='grain_yield_original'
        else:
            continue
        z=source.loc[g.index]
        def assoc(x):
            s=x[score]
            X=pd.get_dummies(x[cols].astype(str),dtype=float)
            adjusted=np.column_stack([np.ones(len(x)),X,s])
            return np.cov(s,x[y],ddof=0)[0,1]/s.var(ddof=0),np.linalg.lstsq(adjusted,x[y],rcond=None)[0][-1]
        ma,sd=a[score].mean(),a[score].std()
        X=np.column_stack([np.ones(len(a)),pd.get_dummies(a[cols].astype(str),dtype=float),(a[score]-ma)/sd])
        P=10*np.eye(X.shape[1])
        P[0,0]=0
        beta=np.linalg.solve(X.T@X+P,X.T@a[y])[-1]
        m=metrics(g)
        shift=g.disease-g.base
        row=dict(design=design,algorithm=algo,representation=label,coefficient_ridge=beta,ks_statistic=ks_statistic(a[score],z[score]),
                 prediction_shift_mean=shift.mean(),prediction_shift_sd=shift.std(),
                 prediction_shift_min=shift.min(),prediction_shift_max=shift.max(),
                 test_outside_train_range=(~z[score].between(a[score].min(),a[score].max())).mean(),
                 mbe_squared_share=m['delta_mbe_squared']/m['delta_mse'],**m)
        for scope,group in [('train',a),('test',z)]:
            crude,adj=assoc(group)
            row.update({scope+'_crude_slope':crude,scope+'_adjusted_slope':adj,
                        **{scope+'_'+k:v for k,v in describe(group,score).items()}})
        output.append(row)
        g.assign(prediction_shift=shift,score=z[score]).to_csv(R/f'Failure_Paired_Shift_{design}_{algo}_{label}.csv',index=True)
    pd.DataFrame(output).to_csv(R/'Failure_Case_Diagnostics.csv',index=False)

if __name__=='__main__':
    gate()
    overview()
    diagnostics(frozen_results())
