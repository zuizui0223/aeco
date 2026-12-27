"""Buffered regional test of seasonal voucher pair features, using PR52 frozen responses."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
out=Path('results/acoustic_seasonal')
d=pd.read_csv('results/regional_community_composition/region_community.csv')
prior=pd.read_csv('results/regional_structure_overlap/region_structure.csv')
assert d[['km','block','structure']].equals(prior[['km','block','structure']])
assert np.allclose(d.contribution,prior.contribution)
labels=sorted(d.structure.unique())
t=pd.read_csv('rain.csv').query('built_n>0')
t=t[~t.species.isin(pd.read_csv('results/fixed_pool/excluded.csv').species)]
assert len(t)==408
portfolio={r.species:set(r.portfolio.split(';')) for r in t.itertuples()}
pairs=pd.read_csv(out/'pairs.csv')
coverage=pd.read_csv(out/'coverage.csv')
assert set(pairs.species_a)|set(pairs.species_b)<=set(portfolio)
direct=pd.read_csv(out/'acoustic_pairs.csv')
audio=pd.read_csv(out/'acoustic_coverage.csv')
assert set(direct.species_a)|set(direct.species_b)<=set(portfolio)
rows=[]
for b in sorted(d.block.unique()):
    q=pairs[pairs.block==b]
    z=coverage[coverage.block==b]
    row=dict(block=b,voucher_localities=int(z.voucher_locality_months.sum()),
        voucher_species=int(z.voucher_species.sum()),calendar_species=int(z.calendar_species.sum()),
        spatial_pairs=len(q),known_pairs=int(q.both_calendar.sum()),
        seasonal_pairs=int((q.near_shared_months>0).sum()))
    direct_b=direct[direct.block==b].drop_duplicates(['species_a','species_b'])
    caudio=audio[audio.block==b]
    row.update(acoustic_events=int(caudio.events.sum()),acoustic_species=int(caudio.species.sum()),acoustic_pairs=len(direct_b))
    for label in labels:
        features=dict(row,structure=label)
        for key,sub in [('sp',q),('season',q[q.near_shared_months>0]),('audio',direct_b)]:
            a=[portfolio[s] for s in sub.species_a]
            c=[portfolio[s] for s in sub.species_b]
            n=len(a)
            both=sum(label in x and label in y for x,y in zip(a,c))
            mixed=sum((label in x)!=(label in y) for x,y in zip(a,c))
            features.update({key+'_both':both/n if n else np.nan,
                key+'_mixed':mixed/n if n else np.nan,
                key+'_jaccard':np.mean([len(x&y)/len(x|y) for x,y in zip(a,c)]) if n else np.nan,
                key+'_identical':np.mean([x==y for x,y in zip(a,c)]) if n else np.nan})
        rows.append(features)
d=d.merge(pd.DataFrame(rows),on=['block','structure'],validate='many_to_one')
d.to_csv(out/'region_support.csv',index=False)
region=d[['block','voucher_localities','voucher_species','calendar_species','spatial_pairs','known_pairs','seasonal_pairs','acoustic_events','acoustic_species','acoustic_pairs']].drop_duplicates()
region.to_csv(out/'target_region_coverage.csv',index=False)
print(region.to_string(index=False),flush=True)
# Same design and inner selection as PR52, with coverage features included in each arm.
source=Path(__file__).with_name('regional_structure_overlap.py')
code=source.read_text()
exec(compile(code[code.index('# Design features available'):code.index('preds=[]')],str(source),'exec'))
prior_source=Path(__file__).with_name('regional_community_composition.py').read_text()
exec(compile(prior_source[prior_source.index('trait_features='):prior_source.index('phycols=add_columns')],str(source),'exec'))
base=np.r_[basecols,p,p+1,add_columns(trait_features),add_columns(phy_features)]
supportcols=add_columns(['voucher_localities','voucher_species','calendar_species','spatial_pairs','known_pairs','seasonal_pairs','acoustic_events','acoustic_species','acoustic_pairs'])
spcols=add_columns(['sp_both','sp_mixed','sp_jaccard','sp_identical'])
secols=add_columns(['season_both','season_mixed','season_jaccard','season_identical'])
audiocols=add_columns(['audio_both','audio_mixed','audio_jaccard','audio_identical'])
models=[('grid_coverage',np.r_[base,supportcols]),('spatial',np.r_[base,supportcols,spcols]),
    ('seasonal',np.r_[base,supportcols,spcols,secols]),('acoustic',np.r_[base,supportcols,spcols,audiocols]),('combined',np.r_[base,supportcols,spcols,secols,audiocols])]
exec(compile(prior_source[prior_source.index('def fit_many'):prior_source.index('evaluation=')],str(source),'exec'))
records=[];audit=[]
for km in (200,100):
    for scope in ('all','pairs'):
        for supported in ('all','voucher','audio','both'):
            universe=np.flatnonzero((d.km==km)&((d.local_n>=2) if scope=='pairs' else True)&((d.seasonal_pairs>0) if supported in ('voucher','both') else True)&((d.acoustic_pairs>0) if supported in ('audio','both') else True))
            for buffer in (0,1):
                for b in sorted(set(blockid[universe])):
                    tr,te=split(universe,b,buffer)
                    enough=len(set(blockid[tr]))>=4 and sum(len(set(blockid[split(tr,k,buffer)[0]]))>=3 for k in set(blockid[tr]))>=3
                    # Require at least two training regions with seasonal information for any seasonal prediction.
                    train_support=len(set(blockid[tr[d.seasonal_pairs.iloc[tr].to_numpy()>0]]))
                    if not enough:
                        audit.append([km,scope,supported,buffer,b,'insufficient_training',train_support])
                        continue
                    audit.append([km,scope,supported,buffer,b,'scored',train_support])
                    for model,cols in models:
                        train_audio=len(set(blockid[tr[d.acoustic_pairs.iloc[tr].to_numpy()>0]]))
                        if model in ('seasonal','combined') and train_support<2:continue
                        if model in ('acoustic','combined') and train_audio<2:continue
                        alpha=choose(tr,cols,buffer)
                        v=fit(tr,te,cols,alpha)
                        records.extend([km,scope,supported,buffer,b,d.structure.iloc[i],model,Y[i],pred,alpha] for i,pred in zip(te,v))
pd.DataFrame(audit,columns=['km','scope','supported','buffer','block','status','train_supported_blocks']).to_csv(out/'fold_audit.csv',index=False)
pred=pd.DataFrame(records,columns=['km','scope','supported','buffer','block','structure','model','observed','predicted','alpha'])
pred.to_csv(out/'predictions.csv',index=False)
rows=[]
for key,g in pred.groupby(['km','scope','supported','buffer','block','model']):
    y,v=g.observed.to_numpy(),g.predicted.to_numpy()
    rho=spearmanr(y,v).statistic if len(y)>=3 and np.ptp(y)>1e-12 and np.ptp(v)>1e-12 else np.nan
    rows.append([*key,len(y),np.mean((y-v)**2),np.mean(abs(y-v)),rho])
fold=pd.DataFrame(rows,columns=['km','scope','supported','buffer','block','model','n','mse','mae','rho'])
fold.to_csv(out/'folds.csv',index=False)
summary=[]
for key,g in fold.groupby(['km','scope','supported','buffer']):
    a=g.pivot(index='block',columns='model',values='mse')
    b=g.pivot(index='block',columns='model',values='mae')
    c=g.pivot(index='block',columns='model',values='rho')
    for name,added in [('grid_coverage','spatial'),('grid_coverage','seasonal'),('spatial','seasonal'),('spatial','acoustic'),('seasonal','combined')]:
        if added not in a or name not in a:continue
        keep=a[[name,added]].dropna().index
        if not len(keep):continue
        diff=a.loc[keep,name]-a.loc[keep,added]
        r=(c.loc[keep,added]-c.loc[keep,name]).dropna()
        summary.append([*key,name,added,len(keep),np.sqrt(a.loc[keep,name].mean()),np.sqrt(a.loc[keep,added].mean()),
          b.loc[keep,name].mean(),b.loc[keep,added].mean(),int((diff>0).sum()),len(r),c.loc[r.index,name].mean(),c.loc[r.index,added].mean()])
pd.DataFrame(summary,columns=['km','scope','supported','buffer','baseline','added','blocks','rmse_base','rmse_added','mae_base','mae_added','blocks_improved','rankable_blocks','rho_base','rho_added']).to_csv(out/'summary.csv',index=False)


# Paired cluster bootstrap on larger 60x40 degree blocks, report exploratory uncertainty.
boot=[]
for key,g in fold.groupby(['km','scope','supported','buffer']):
    for baseline,added in [('spatial','seasonal'),('spatial','acoustic'),('seasonal','combined')]:
        for metric in ['mse','rho']:
            v=g.pivot(index='block',columns='model',values=metric)
            if not {baseline,added}<=set(v):continue
            v=v[[baseline,added]].dropna()
            if not len(v):continue
            delta=(v[baseline]-v[added] if metric=='mse' else v[added]-v[baseline])
            units=np.array([f'{int(x)//2}_{int(y)//2}' for x,y in (b.split('_') for b in v.index)])
            groups=[np.flatnonzero(units==k) for k in np.unique(units)]
            rng=np.random.default_rng(53101)
            samples=[delta.to_numpy()[np.concatenate([groups[j] for j in rng.integers(len(groups),size=len(groups))])].mean() for _ in range(4999)]
            low,high=np.quantile(samples,[.025,.975]) if len(groups)>=4 else (np.nan,np.nan)
            boot.append([*key,baseline,added,metric,len(v),len(groups),delta.mean(),low,high])
pd.DataFrame(boot,columns=['km','scope','supported','buffer','baseline','added','metric','blocks','clusters','gain','q025','q975']).to_csv(out/'paired_gain.csv',index=False)
