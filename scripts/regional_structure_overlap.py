"""Spatially buffered prediction of fixed-pool structure contributions."""
from pathlib import Path
previous=Path(__file__).with_name('all_structure_overlap.py')
exec(compile(previous.read_text().split('observed = W @ base')[0],str(previous),'exec'))
from scipy.stats import spearmanr
out=Path('results/regional_structure_overlap')
out.mkdir(exist_ok=True,parents=True)
all_grids=pd.concat([g for _,g in frames],ignore_index=True)
assert len(all_grids)==A.shape[1]
assert np.array_equal(all_grids.block.to_numpy(),blocks)
assert np.allclose(W@base.sum(1),[.04562742327888486,.038861321260029016])
rows=[]
for scale,km in enumerate([200,100]):
    for block in np.unique(blocks[W[scale]>0]):
        sel=(blocks==block)&(W[scale]>0)
        grid=A[np.ix_(ids,sel)]
        local=grid.any(1)
        n=grid.shape[1]
        delta=base[sel].mean(0)
        for j,label in enumerate(labels):
            keep=local&carrier[:,j]
            k=keep.sum()
            i,l=np.triu_indices(k,1)
            phy=dist[np.ix_(keep,keep)][i,l]
            global_j=overlap[np.ix_(keep,keep)][i,l]
            q=grid[keep].astype(np.int32)
            shared=q@q.T
            total=q.sum(1)
            local_j=shared[i,l]/(total[i]+total[l]-shared[i,l])
            r=rain[keep]
            x,y=map(int,block.split('_'))
            rows.append(dict(km=km,block=block,block_x=x,block_y=y,
                structure=label,contribution=delta[j],local_n=k,
                global_n=int(carrier[:,j].sum()),cells=n,community=int(local.sum()),
                phy_distance=np.nanmean(phy) if np.isfinite(phy).any() else np.nan,
                phy_pairs=int(np.isfinite(phy).sum()),
                genus_fraction=(genera[keep][i]==genera[keep][l]).mean() if k>=2 else np.nan,
                family_fraction=(families[keep][i]==families[keep][l]).mean() if k>=2 else np.nan,
                seasonality=r.mean() if k else np.nan,
                seasonality_difference=np.abs(r[i]-r[l]).mean() if k>=2 else np.nan,
                log_range=np.log1p(sizes[keep]).mean() if k else np.nan,
                overlap_global=global_j.mean() if k>=2 else np.nan,
                overlap_local=local_j.mean() if k>=2 else np.nan))
d=pd.DataFrame(rows)
for km in [200,100]:
    g=d[d.km==km]
    assert np.allclose(g.groupby('structure').contribution.mean().reindex(labels),W[[200,100].index(km)]@base)
d.to_csv(out/'region_structure.csv',index=False)
# Design features available before scoring held-out block.
d['lon_sin']=np.sin(np.radians(-165+30*d.block_x))
d['lon_cos']=np.cos(np.radians(-165+30*d.block_x))
d['lat']=(-80+20*d.block_y)/90
for c in ['global_n','local_n','cells','community']:
    d['log_'+c]=np.log1p(d[c])
controls=['log_global_n','log_local_n','log_cells','log_community','phy_distance',
          'genus_fraction','family_fraction','seasonality','seasonality_difference',
          'log_range','lon_sin','lon_cos','lat']
cats=pd.get_dummies(d.structure,dtype=float).reindex(columns=labels,fill_value=0)
D=np.column_stack([d[controls+['overlap_global','overlap_local']].to_numpy(),cats.to_numpy()])
p=len(controls)
# Missing continuous quantities are imputed from training only, with indicators.
# All models have the same availability indicators for pair-based predictors.
D=np.column_stack([D,np.isnan(D[:,:p]).astype(float), (d.local_n<2).astype(float)])
basecols=np.r_[np.arange(p),np.arange(p+2,D.shape[1])]
Y=d.contribution.to_numpy()
coords=d[['block_x','block_y']].to_numpy()
blockid=d.block.to_numpy()
def distances(i, j):
    dx=np.abs(coords[i,0]-coords[j,0])
    return np.maximum(np.minimum(dx,12-dx),np.abs(coords[i,1]-coords[j,1]))
def split(universe,b,buffer):
    te=universe[blockid[universe]==b]
    tr=universe[distances(universe,te[0])>buffer]
    assert not set(blockid[tr])&set(blockid[te])
    return tr,te
def weights(idx):
    _,iv,ct=np.unique(blockid[idx],return_inverse=True,return_counts=True)
    w=1/ct[iv]
    return w/w.mean()
def fit(tr,te,cols,alpha):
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
    co=np.linalg.solve(prod@x+alpha*np.eye(len(cols)),prod@(Y[tr]-ymean))
    return ymean+z@co
def choose(tr,cols,buffer):
    candidates=[.1,1.,10.,100.]
    errors=np.zeros(len(candidates))
    n=0
    for b in sorted(set(blockid[tr])):
        train,test=split(tr,b,buffer)
        if len(set(blockid[train]))<3:continue
        n+=1
        for i,a in enumerate(candidates):
            v=fit(train,test,cols,a)
            errors[i]+=np.mean((Y[test]-v)**2)
    assert n>=3
    return candidates[int(errors.argmin())]
preds=[]
for km in [200,100]:
    for scope in ['pairs','all']:
        universe=np.flatnonzero((d.km==km)&((d.local_n>=2) if scope=='pairs' else np.ones(len(d),bool)))
        for buffer in [0,1]:
            for b in sorted(set(blockid[universe])):
                tr,te=split(universe,b,buffer)
                assert len(set(blockid[tr]))>=4
                for model,cols in [('controls',basecols),('global_overlap',np.r_[basecols,p]),('local_overlap',np.r_[basecols,p+1])]:
                    a=choose(tr,cols,buffer)
                    v=fit(tr,te,cols,a)
                    preds.extend(dict(km=km,scope=scope,buffer=buffer,model=model,block=b,
                      structure=d.structure.iloc[i],observed=Y[i],predicted=p,alpha=a,
                      train_blocks=len(set(blockid[tr]))) for i,p in zip(te,v))
pred=pd.DataFrame(preds)
pred.to_csv(out/'predictions.csv',index=False)
# Evaluate all models on identical held-out rows. Use each region equally.
detail=[]
for key,g in pred.groupby(['km','scope','buffer','model','block']):
    y=g.observed.to_numpy(); v=g.predicted.to_numpy()
    rho=spearmanr(y,v).statistic if len(y)>=3 and np.ptp(y)>1e-12 and np.ptp(v)>1e-12 else np.nan
    detail.append([*key,len(g),np.mean((y-v)**2),np.mean(abs(y-v)),rho])
fold=pd.DataFrame(detail,columns=['km','scope','buffer','model','block','n','mse','mae','rho'])
fold.to_csv(out/'folds.csv',index=False)
summary=[]
for key,g in fold.groupby(['km','scope','buffer']):
    a=g.pivot(index='block',columns='model',values='mse')
    b=g.pivot(index='block',columns='model',values='mae')
    c=g.pivot(index='block',columns='model',values='rho')
    # Resample 60x40 degree superblocks as a descriptive uncertainty check.
    units=np.array([f'{int(x)//2}_{int(y)//2}' for x,y in (s.split('_') for s in a.index)])
    groups=[np.flatnonzero(units==k) for k in np.unique(units)]
    rng=np.random.default_rng(51010)
    for mod in ['global_overlap','local_overlap']:
        change=a.controls-a[mod]
        draw=[]
        for _ in range(4999):
            ii=np.concatenate([groups[j] for j in rng.integers(len(groups),size=len(groups))])
            draw.append(change.to_numpy()[ii].mean())
        summary.append([*key,mod,len(a),len(groups),int(g[g.model==mod].n.sum()),
          np.sqrt(a.controls.mean()),np.sqrt(a[mod].mean()),b.controls.mean(),b[mod].mean(),
          int((change>0).sum()),change.mean(),*np.quantile(draw,[.025,.975]),
          c.controls.mean(),c[mod].mean(),int(c.controls.notna().sum())])
s=pd.DataFrame(summary,columns=['km','scope','buffer','model','blocks','superblocks','n',
 'rmse_controls','rmse_overlap','mae_controls','mae_overlap','blocks_improved','mse_gain',
 'gain_q025','gain_q975','rho_controls','rho_overlap','rankable_blocks'])
s.to_csv(out/'summary.csv',index=False)
print(s.to_string(index=False),flush=True)
