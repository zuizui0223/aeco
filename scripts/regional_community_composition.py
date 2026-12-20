"""Regional prediction with grid-level co-occurring community composition."""
from pathlib import Path
regional_source=Path(__file__).with_name('regional_structure_overlap.py')
prior_code=regional_source.read_text()
exec(compile(prior_code.split("d.to_csv(out/'region_structure.csv'")[0],str(regional_source),'exec'))
out=Path('results/regional_community_composition')
out.mkdir(exist_ok=True,parents=True)
previous_table=pd.read_csv('results/regional_structure_overlap/region_structure.csv')
assert np.allclose(d.contribution,previous_table.contribution)
assert d[['km','block','structure']].equals(previous_table[['km','block','structure']])
def weighted_mean(values,weights):
    valid=np.isfinite(values)&(weights>0)
    return np.average(values[valid],weights=weights[valid]) if valid.any() else np.nan
features=[]
for scale,km in enumerate([200,100]):
    for block in np.unique(blocks[W[scale]>0]):
        cell_mask=(blocks==block)&(W[scale]>0)
        grid=A[np.ix_(ids,cell_mask)].astype(np.int32)
        local=np.flatnonzero(grid.any(1))
        grid=grid[local]
        i,j=np.triu_indices(len(local),1)
        # Count each unordered pair once per occupied eligible grid cell.
        pair_weights=(grid@grid.T)[i,j].astype(float)
        assert pair_weights.sum()==np.sum(grid.sum(0)*(grid.sum(0)-1)/2)
        left,right=local[i],local[j]
        phy=dist[left,right]
        same_family=(families[left]==families[right]).astype(float)
        same_genus=(genera[left]==genera[right]).astype(float)
        common=(carrier[left]&carrier[right]).sum(1)
        union=(carrier[left]|carrier[right]).sum(1)
        portfolio_similarity=common/union
        any_shared=(common>0).astype(float)
        identical=(common==union).astype(float)
        composition=grid.sum(1)
        fam_share=np.array([composition[families[local]==f].sum()/composition.sum() for f in np.unique(families[local])])
        genus_share=np.array([composition[genera[local]==g].sum()/composition.sum() for g in np.unique(genera[local])])
        common_features=dict(
          community_mpd=weighted_mean(phy,pair_weights),
          community_same_family=weighted_mean(same_family,pair_weights),
          community_same_genus=weighted_mean(same_genus,pair_weights),
          family_concentration=(fam_share**2).sum(),genus_concentration=(genus_share**2).sum(),
          community_portfolio_similarity=weighted_mean(portfolio_similarity,pair_weights),
          community_any_shared=weighted_mean(any_shared,pair_weights),
          community_identical=weighted_mean(identical,pair_weights))
        for k,label in enumerate(labels):
            a,b=carrier[left,k],carrier[right,k]
            both=a&b
            mixed=a^b
            neither=~(a|b)
            total=pair_weights.sum()
            assert np.isclose(pair_weights[both].sum()+pair_weights[mixed].sum()+pair_weights[neither].sum(),total)
            f=dict(km=km,block=block,structure=label,**common_features,
                both_fraction=pair_weights[both].sum()/total,
                mixed_fraction=pair_weights[mixed].sum()/total,
                focal_prevalence=grid[carrier[local,k]].sum()/grid.sum(),
                both_mpd=weighted_mean(phy,pair_weights*both),
                mixed_mpd=weighted_mean(phy,pair_weights*mixed),
                neither_mpd=weighted_mean(phy,pair_weights*neither),
                mixed_same_family=weighted_mean(same_family,pair_weights*mixed),
                mixed_same_genus=weighted_mean(same_genus,pair_weights*mixed),
                both_portfolio_similarity=weighted_mean(portfolio_similarity,pair_weights*both),
                mixed_portfolio_similarity=weighted_mean(portfolio_similarity,pair_weights*mixed),
                neither_portfolio_similarity=weighted_mean(portfolio_similarity,pair_weights*neither))
            features.append(f)
d=d.merge(pd.DataFrame(features),on=['km','block','structure'],validate='one_to_one')
assert len(d)==len(previous_table)
d.to_csv(out/'region_community.csv',index=False)
# Reuse the frozen controls, category encoding, target, folds and evaluation.
start=prior_code.index('# Design features available')
stop=prior_code.index('preds=[]')
exec(compile(prior_code[start:stop],str(regional_source),'exec'))
phy_features=['community_mpd','community_same_family','community_same_genus',
    'family_concentration','genus_concentration','both_mpd','mixed_mpd','neither_mpd',
    'mixed_same_family','mixed_same_genus']
trait_features=['community_portfolio_similarity','community_any_shared','community_identical',
    'both_fraction','mixed_fraction','focal_prevalence','both_portfolio_similarity',
    'mixed_portfolio_similarity','neither_portfolio_similarity']
def add_columns(names):
    global D
    x=d[names].to_numpy(float)
    start=D.shape[1]
    D=np.column_stack([D,x,np.isnan(x).astype(float)])
    return np.arange(start,D.shape[1])
phycols=add_columns(phy_features)
traitcols=add_columns(trait_features)
overcols=np.r_[basecols,p,p+1]
models=[('controls',basecols),('overlap',overcols),('phylogeny',np.r_[overcols,phycols]),
    ('combinations',np.r_[overcols,traitcols]),('combined',np.r_[overcols,phycols,traitcols])]
# Share the train-only preprocessing over the four candidate ridge penalties.
def fit_many(tr,te,cols,alphas):
    x=D[np.ix_(tr,cols)].copy()
    z=D[np.ix_(te,cols)].copy()
    med=np.array([np.nanmedian(a) if np.isfinite(a).any() else 0 for a in x.T])
    x=np.where(np.isfinite(x),x,med)
    z=np.where(np.isfinite(z),z,med)
    w=weights(tr)
    mean=np.average(x,axis=0,weights=w)
    sd=np.sqrt(np.average((x-mean)**2,axis=0,weights=w))
    sd=np.where(sd>1e-10,sd,1)
    x=(x-mean)/sd
    z=(z-mean)/sd
    ymean=np.average(Y[tr],weights=w)
    prod=x.T*w
    lhs=prod@x
    rhs=prod@(Y[tr]-ymean)
    return np.array([ymean+z@np.linalg.solve(lhs+a*np.eye(len(cols)),rhs) for a in alphas])
def fit(tr,te,cols,alpha):
    return fit_many(tr,te,cols,[alpha])[0]
def choose(tr,cols,buffer):
    candidates=[.1,1.,10.,100.]
    errors=np.zeros(len(candidates))
    n=0
    for b in sorted(set(blockid[tr])):
        train,test=split(tr,b,buffer)
        if len(set(blockid[train]))<3:continue
        n+=1
        v=fit_many(train,test,cols,candidates)
        errors+=np.mean((Y[test]-v)**2,axis=1)
    assert n>=3
    return candidates[int(errors.argmin())]
evaluation=prior_code[stop:]
evaluation=evaluation.replace("[('controls',basecols),('global_overlap',np.r_[basecols,p]),('local_overlap',np.r_[basecols,p+1])]",'models')
evaluation=evaluation.replace("for mod in ['global_overlap','local_overlap']:", "for mod in ['overlap','phylogeny','combinations','combined']:")
exec(compile(evaluation,str(regional_source),'exec'))
# Also ask whether composition improves on the overlapping-ranges model.
compare=[]
for key,g in fold.groupby(['km','scope','buffer']):
    a=g.pivot(index='block',columns='model',values='mse')
    for mod in ['phylogeny','combinations','combined']:
        change=a.overlap-a[mod]
        units=np.array([f'{int(x)//2}_{int(y)//2}' for x,y in (s.split('_') for s in a.index)])
        groups=[np.flatnonzero(units==k) for k in np.unique(units)]
        rng=np.random.default_rng(52010)
        draw=[]
        for _ in range(4999):
            ix=np.concatenate([groups[j] for j in rng.integers(len(groups),size=len(groups))])
            draw.append(change.to_numpy()[ix].mean())
        compare.append([*key,mod,np.sqrt(a.overlap.mean()),np.sqrt(a[mod].mean()),
            int((change>0).sum()),change.mean(),*np.quantile(draw,[.025,.975])])
pd.DataFrame(compare,columns=['km','scope','buffer','model','rmse_overlap_only','rmse_composition',
    'blocks_improved','mse_gain','gain_q025','gain_q975']).to_csv(out/'incremental.csv',index=False)
