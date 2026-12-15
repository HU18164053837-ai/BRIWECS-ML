from frozen_analysis import *

def aggregate(g):
    pooled=metrics(g)
    within=pd.DataFrame([metrics(z) for _,z in g.groupby('env')]).mean()
    return dict(pooled_gain_mae=pooled['gain_mae'],macro_gain_mae=within.gain_mae,
                pooled_gain_rho=pooled['gain_rho'],macro_gain_rho=within.gain_rho)

def refit_pairs(data):
    for (design,fold,algo),g in data.groupby(['design','fold','algorithm']):
        if design=='WSU':
            g=g.assign(env=int(fold))
        base='baseline' if design=='WSU' else 'M0'
        for model in sorted(set(g.model)-{base}):
            yield paired(g.assign(split=fold),base,model).assign(
                design=design,algorithm=algo,representation=model)

def summarize_all(data):
    rows=[]
    for (design,algo,rep),g in data.groupby(['design','algorithm','representation']):
        if design=='WSU':
            g=g.assign(env=pd.to_numeric(g.env,errors='raise').astype(int))
        groups=list(g.groupby('env')) if design=='WSU' else [('All',g)]
        for env,z in groups:
            rows.append(dict(design=design,algorithm=algo,representation=rep,env=str(int(float(env))) if design=='WSU' else str(env),**aggregate(z)))
    return pd.DataFrame(rows)

def heading():
    source=pd.read_csv(R/'Heading_Predictions.csv')
    rng=np.random.default_rng(42)
    out=[]
    for (design,algo,model),g in source.groupby(['design','algorithm','model']):
        error=abs(g.predicted-g.observed)
        shadow=g.assign(base=g.observed+error,disease=g.observed)
        out.append(dict(design=design,algorithm=algo,model=model,n=len(g),**bootstrap(shadow,rng)))
    pd.DataFrame(out).to_csv(R/'TableS4_Matched_Heading_Ridge_and_CatBoost.csv',index=False)
    increments=[]
    for (design,algo),g in source.groupby(['design','algorithm']):
        for base,added in [('M0','M1'),('M2','M3')]:
            q=paired(g.assign(split=design),base,added)
            increments.append(dict(design=design,algorithm=algo,baseline=base,added=added,**bootstrap(q,rng)))
    pd.DataFrame(increments).to_csv(R/'Heading_Increments.csv',index=False)

def compare():
    fixed=pd.concat([g.assign(design=d,fold=f,algorithm=a,representation=m) for d,f,a,m,g in pair_specs()])
    base=summarize_all(fixed)
    for mode,out in [('relative','Table3_Relative_Yield_Sensitivity.csv'),('nested','NestedCV_Sensitivity.csv')]:
        path=R/f'{mode.capitalize()}_Predictions.csv'
        fallback=sorted((R/f'{mode}_folds').glob('*.csv'))
        if path.exists() or fallback:
            source=pd.read_csv(path) if path.exists() else pd.concat([pd.read_csv(x) for x in fallback],ignore_index=True)
            if not path.exists():
                complete=source.groupby('design').fold.nunique()
                required=pd.Series([d for d,*other in folds()]).value_counts()
                whole=[d for d in complete.index if complete[d]==required[d]]
                source=source[source.design.isin(whole)|source.design.eq('WSU')]
                if source.empty:
                    continue
            fitted=pd.concat(list(refit_pairs(source)))
            key=['design','split','algorithm','representation']
            for levels,g in fitted.groupby(key):
                design,fold,algo,model=levels
                original=fixed[fixed.design.eq(design)&fixed.fold.eq(str(fold))&fixed.algorithm.eq(algo)&fixed.representation.eq(model)]
                assert set(original.index)==set(g.index) and len(original)==len(g)
                observed=original.loc[g.index,'observed']
                if mode=='relative':
                    observed=observed-observed.groupby(g.env).transform('mean')
                np.testing.assert_allclose(g.observed,observed,atol=1e-9,rtol=0)
            result=summarize_all(fitted)
            merged=base.merge(result,on=['design','algorithm','representation','env'],
                              suffixes=('_fixed','_'+mode),validate='one_to_one')
            assert len(merged)==len(result)
            if path.exists():
                assert len(merged)==len(base)
            merged.to_csv(R/(out if path.exists() else out.replace('.csv','_PARTIAL.csv')),index=False)
            if mode=='nested':
                source[['design','fold','algorithm','model','settings','inner_cv_mae']].drop_duplicates().to_csv(
                    R/'NestedCV_Selected_Settings.csv',index=False)

if __name__=='__main__':
    heading()
    compare()
