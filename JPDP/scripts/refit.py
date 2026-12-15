from inputs import *
import json
import os
import sys
from itertools import product

if os.environ.get('JPDP_PY_DEPS'):
    sys.path.append(os.environ['JPDP_PY_DEPS'])
from catboost import CatBoostRegressor

params=json.loads((D/'model_config.json').read_text())['models']['CatBoost']
rng_seed=42

def fit(a,z,cats,fields,target,algo,setting):
    assert a.index.is_unique and z.index.is_unique and not a.index.intersection(z.index).size
    assert a[target].notna().all()
    if algo=='CatBoost':
        options={**params,**setting, 'thread_count':int(os.environ.get('JPDP_THREADS',params['thread_count']))}
        model=CatBoostRegressor(**options)
        model.fit(a[cats+fields],a[target],cat_features=cats)
        return model.predict(z[cats+fields],thread_count=options['thread_count'])
    x=pd.get_dummies(a[cats].astype(str),dtype=float)
    y=pd.get_dummies(z[cats].astype(str),dtype=float).reindex(columns=x.columns,fill_value=0)
    m=a[fields].mean()
    s=a[fields].std().fillna(1).replace(0,1)
    X=np.column_stack([np.ones(len(a)),x,(a[fields]-m)/s])
    Y=np.column_stack([np.ones(len(z)),y,(z[fields]-m)/s])
    penalty=setting['alpha']*np.eye(X.shape[1])
    penalty[0,0]=0
    return Y@np.linalg.solve(X.T@X+penalty,X.T@a[target])

def inner_select(a,cats,fields,target,algo):
    settings=([dict(alpha=k) for k in [.1,1,10,50,100,500]] if algo=='Ridge'
              else [dict(depth=d,l2_leaf_reg=l) for d,l in product([4,6],[3,5,10])])
    envs=np.random.default_rng(rng_seed).permutation(sorted(a.env.unique()))
    masks=[a.env.isin(x) for x in np.array_split(envs,min(3,len(envs)))]
    def loss(option):
        return sum(abs(fit(a.loc[~v],a.loc[v],cats,fields,target,algo,option)-a.loc[v,target]).sum()
                   for v in masks)/len(a)
    scores=[loss(k) for k in settings]
    best=int(np.argmin(scores))
    return settings[best],scores[best]

def write(name,items):
    pd.concat(items,ignore_index=True).to_csv(R/name,index=False)

def run(mode):
    cols=['BRISONr','Treatment']
    target='Seedyield'
    predictions=[]
    if mode=='heading':
        models={'M0':[],'M1':['disease'],'M2':['BBCH59'],'M3':['BBCH59','disease'],
                'M4':['BBCH59','disease','disease_x_heading','disease_x_HN','disease_x_WF']}
        for name in ['Later','RHH']:
            mask=b.BBCH59.notna()
            a=b[mask&b.domain.eq('Original')]
            z=b[mask&b.domain.eq(name)]
            prior=p1[p1.split.eq(f'BRI_{name}_heading_complete')]
            assert len(prior)==5*len(z)
            for model,fields in models.items():
                old=prior[prior.model.eq(model)].set_index('unit').loc[z.index]
                np.testing.assert_allclose(old.predicted,fit(a,z,cols,fields,target,'Ridge',dict(alpha=10)),atol=1e-8)
                for algo,value in [('Ridge',old.predicted),('CatBoost',fit(a,z,cols,fields,target,'CatBoost',{}))]:
                    predictions.append(pd.DataFrame(dict(design=name,fold=name,env=z.env,unit=z.index,model=model,
                                                         algorithm=algo,observed=z[target],predicted=value)))
        write('Heading_Predictions.csv',predictions)
        return
    tuning_cache={}
    mode_checkpoint=R/f'{mode}_folds'
    mode_checkpoint.mkdir(exist_ok=True)
    filter_design=os.environ.get('JPDP_SCOPE')
    for design,fold,data,tr,te,key1,key2 in folds():
        if filter_design and design not in filter_design.split(','):
            continue
        fold_list=os.environ.get('JPDP_FOLDS')
        if fold_list and fold not in fold_list.split(','):
            continue
        checkpoint=mode_checkpoint/f'{design}_{fold}.csv'
        if checkpoint.exists():
            continue
        predictions=[]
        a=data.loc[tr].copy()
        z=data.loc[te].copy()
        if design=='WSU':
            cats=['cultivar_id','management_id']
            y='grain_yield_original'
            models={'baseline':[],'T_last':['latest_severity'],'T_partial':['partial_AUDPC'],
                    'T_normalized':['normalized_AUDPC']}
        else:
            cats=cols
            y=target
            models={'M0':[],'M1':['disease']}
        yobs=z[y]
        if mode=='relative':
            a[y]=a[y]-a.groupby('env')[y].transform('mean')
            yobs=yobs-z.groupby('env')[y].transform('mean')
        for algo in ['Ridge','CatBoost']:
            for model,fields in models.items():
                option=dict(alpha=10) if algo=='Ridge' else {}
                cv_mae=np.nan
                if mode=='nested':
                    signature=(tuple(a.index),tuple(fields),algo)
                    if signature not in tuning_cache:
                        tuning_cache[signature]=inner_select(a,cats,fields,y,algo)
                    option,cv_mae=tuning_cache[signature]
                value=fit(a,z,cats,fields,y,algo,option)
                predictions.append(pd.DataFrame(dict(design=design,fold=fold,env=z.env,unit=z.index,model=model,
                                                     algorithm=algo,observed=yobs,predicted=value,
                                                     settings=json.dumps(option),inner_cv_mae=cv_mae)))
        temp=checkpoint.with_suffix('.tmp')
        pd.concat(predictions,ignore_index=True).to_csv(temp,index=False)
        temp.replace(checkpoint)
        print(mode,design,fold,flush=True)
    items=sorted(mode_checkpoint.glob('*.csv'))
    if filter_design and not os.environ.get('JPDP_FOLDS'):
        write(f'{mode.capitalize()}_{filter_design.replace(chr(44),chr(95))}_Predictions.csv',[pd.read_csv(i) for i in items if i.stem.split('_')[0] in filter_design.split(',')])
    if len(items)==len(list(folds())):
        write(f'{mode.capitalize()}_Predictions.csv',[pd.read_csv(i) for i in items])

if __name__=='__main__':
    if sys.argv[1]!='nested' or not (R/'Nested_Predictions.csv').exists():
        run(sys.argv[1])
