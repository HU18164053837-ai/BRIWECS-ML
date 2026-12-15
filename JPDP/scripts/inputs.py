from pathlib import Path
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
D = ROOT / 'data'
R = ROOT / 'results'
b = pd.read_csv(D/'BRIWECS_Expanded_Strict.csv').set_index('unit_id', drop=False)
w = pd.read_csv(D/'WSU_767_Plots_Assembled_Features.csv').set_index('plot_id', drop=False)
w['env']=w.year
visits = pd.read_csv(D/'WSU_3451_Assessments.csv')
p1 = pd.read_csv(D/'Phase4C1_Paired_Predictions.csv', low_memory=False).assign(algorithm='Ridge')
p2 = pd.read_csv(D/'Phase4C2_Paired_Predictions.csv', low_memory=False)

def paired(p, base, disease):
    x = p[p.model.eq(base)].set_index('unit')
    y = p[p.model.eq(disease)].set_index('unit')
    assert x.index.is_unique and y.index.is_unique and set(x.index)==set(y.index)
    y = y.loc[x.index]
    np.testing.assert_array_equal(x.observed, y.observed)
    return x[['split','env','observed']].assign(base=x.predicted, disease=y.predicted)

def folds():
    orig = b.domain.eq('Original')
    for domain in ['Later','RHH']:
        yield domain, domain, b, orig, b.domain.eq(domain), 'BRI_'+domain+'_base', 'BRI_'+domain
    for col, label in [('env','LOSYO'),('Location','LOLO'),('Year','LOYO')]:
        for value in sorted(b[col].unique()):
            yield label, str(value), b, b[col].ne(value), b[col].eq(value), f'BRI_V4_{col}_{value}', f'BRI_{label}_{value}'
    for year in sorted(w.year.unique()):
        key = f'WSU_4years_LOYO_{year}'
        yield 'WSU',str(year),w,w.year.ne(year),w.year.eq(year),key,key

def pair_specs():
    for design,fold,data,tr,te,key1,key2 in folds():
        for algo, df, key in [('Ridge',p1,key1),('CatBoost',p2,key2)]:
            labels = ['M1']
            base = 'M0'
            if design=='WSU':
                df=p2
                base='baseline'
                labels=['T_last','T_partial','T_normalized']
            df = df[df.split.eq(key)&df.algorithm.eq(algo)]
            for label in labels:
                g=paired(df,base,label)
                assert set(g.index)==set(data.index[te])
                assert not set(data.index[tr])&set(g.index)
                ycol='grain_yield_original' if design=='WSU' else 'Seedyield'
                np.testing.assert_allclose(g.observed,data.loc[g.index,ycol])
                yield design,fold,algo,label,g

def gain(g):
    return abs(g.base-g.observed)-abs(g.disease-g.observed)

def gate():
    assert b.index.is_unique and w.index.is_unique
    assert b.domain.value_counts().to_dict()=={'Original':8539,'RHH':2180,'Later':1641}
    assert b.env.nunique()==21 and len(w)==767 and len(visits)==3451
    assert set(visits.plot_id)==set(w.index)
    for d,n,pooled,macro in [('Later',1438,-.698,-.487),('RHH',2177,None,None)]:
        h=p1[p1.split.eq(f'BRI_{d}_heading_complete')]
        z=paired(h,'M0','M1')
        assert len(z)==n
        if pooled is not None:
            np.testing.assert_allclose([gain(z).mean(),gain(z).groupby(z.env).mean().mean()], [pooled,macro],atol=.0005)
    for d,expected in [('Later',[-1.534,None]),('RHH',[.063,-.700])]:
        z=paired(p2[p2.split.eq('BRI_'+d)],'M0','M1')
        assert abs(gain(z).mean()-expected[0])<.0005
        if expected[1] is not None:
            assert abs(gain(z).groupby(z.env).mean().mean()-expected[1])<.0005
    m=p2[p2.split.eq('WSU_4years_LOYO_2023')&p2.algorithm.eq('CatBoost')]
    e=m.groupby('model').error.apply(lambda x:abs(x).mean())
    np.testing.assert_allclose(e[['baseline','T_last','T_partial','T_normalized']],[18.341,27.961,27.006,28.492],atol=.0005)
    (R/'Gate1.txt').write_text('PASS: domain and site-year counts, heading cohorts, held-out CatBoost gains, WSU plot and visit counts, and 2023 CatBoost MAEs.\n')

if __name__=='__main__':
    gate()
    print('Gate 1 PASS; paired comparisons:',len(list(pair_specs())))
