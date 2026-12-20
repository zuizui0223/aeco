"""Category-level overlap test with a fixed pool, using joint regional permutations."""
from pathlib import Path
mechanism_source = Path(__file__).with_name('foam_mechanisms.py')
setup = mechanism_source.read_text().split('def metric(mask):')[0]
setup = setup[:setup.index('labels2=')] + setup[setup.index('rain=t.loc'): ]
exec(compile(setup, str(mechanism_source), 'exec'))
from scipy.stats import rankdata
out = Path('results/all_structure_overlap')
out.mkdir(parents=True, exist_ok=True)
carrier = B[ids].astype(bool)
assert carrier.shape == (408,13)
families = t.loc[ids,'family_as_used'].to_numpy()
genera = t.loc[ids,'genus'].to_numpy()
sizes = np.array([len(o) for o in occ])
observed = W @ base
rows = []
for j,label in enumerate(labels):
    keep = carrier[:,j]
    n = keep.sum()
    i,k = np.triu_indices(n,1)
    phy = dist[np.ix_(keep,keep)][i,k]
    geo = overlap[np.ix_(keep,keep)][i,k]
    r = rain[keep]
    rows.append(dict(structure=label, species=n, matched=int(covered[keep].sum()),
        phy_pairs=int(np.isfinite(phy).sum()), phy_distance=np.nanmean(phy) if np.isfinite(phy).any() else np.nan,
        overlap=geo.mean() if len(geo) else np.nan, seasonality=r.mean(),
        seasonality_difference=np.abs(r[i]-r[k]).mean() if len(i) else np.nan,
        family_pair_fraction=(families[keep][i]==families[keep][k]).mean() if len(i) else np.nan,
        genus_pair_fraction=(genera[keep][i]==genera[keep][k]).mean() if len(i) else np.nan,
        log_range=np.log1p(sizes[keep]).mean(), contribution200=observed[0,j], contribution100=observed[1,j]))
table=pd.DataFrame(rows)
assert np.allclose(observed.sum(1), [.04562742327888486,.038861321260029016])
old=pd.read_csv('results/structure_rarity/structures.csv')
for scale,km in enumerate([200,100]):
    assert np.allclose(observed[scale],old[old.km==km].set_index('structure').loc[labels,'contribution'])
table.to_csv(out/'structure_metrics.csv',index=False)
# Joint null: preserves dependence from overlapping species and from the fixed donor model.
predict=model(set())
rng=np.random.default_rng(50110)
sim=[]
for _ in range(4999):
    regions=reg.copy()
    for g in G:
        regions[g]=rng.permutation(reg[g])
    sim.append(W@predict(regions))
sim=np.round(np.array(sim),12)
obs=np.round(observed,12)
# Sensitivity using phylogeny and seasonality restricted null (same bins as PR49).
gp=[np.array([index[i] for i in g]) for g in G]
prev=mechanism_source.read_text()
exec(compile(prev[prev.index('def cluster(matrix,k):'):prev.index('predict=model(set())')],str(mechanism_source),'exec'))
features=strata(2)
groups_cond=[]
for g,f in zip(G,features):
    sub={}
    for i,row in zip(g,f):
        sub.setdefault((row[0],row[2]),[]).append(i)
    groups_cond.extend(v for v in sub.values() if len(set(reg[v]))>1)
rng=np.random.default_rng(50111)
cond=[]
for _ in range(4999):
    regions=reg.copy()
    for g in groups_cond:
        regions[g]=rng.permutation(reg[g])
    cond.append(W@predict(regions))
cond=np.round(np.array(cond),12)
print('conditional exchangeable species',sum(map(len,groups_cond)),flush=True)
# Partial Spearman: regress ranks of overlap and outcome on the ranked controls.
def partial(X,y):
    z=np.ones((len(X),1)) if X.shape[1]==1 else np.column_stack([np.ones(len(X)),rankdata(X[:,1:],axis=0)])
    x=rankdata(X[:,0])
    x=x-z@np.linalg.lstsq(z,x,rcond=None)[0]
    rr=rankdata(y,axis=1)
    rr-= (z@np.linalg.lstsq(z,rr.T,rcond=None)[0]).T
    div=np.linalg.norm(x)*np.linalg.norm(rr,axis=1)
    return np.divide(rr@x,div,out=np.zeros(len(rr)),where=div>1e-12)
def loo(X,y):
    errors=[]
    for cols in [np.arange(1,X.shape[1]),np.arange(X.shape[1])]:
        Z=np.column_stack([np.ones(len(X)),X[:,cols]])
        e=[]
        for j in range(len(y)):
            use=np.arange(len(y))!=j
            beta=np.linalg.lstsq(Z[use],y[use],rcond=None)[0]
            e.append(y[j]-Z[j]@beta)
        errors.append(np.sqrt(np.mean(np.square(e))))
    return errors
specs=[
    ('unadjusted',['overlap']),
    ('count',['overlap','species']),
    ('primary',['overlap','species','phy_distance','seasonality']),
    ('range_size',['overlap','species','phy_distance','seasonality','log_range']),
    ('climate_similarity',['overlap','species','phy_distance','seasonality','seasonality_difference']),
    ('genus_proxy',['overlap','species','genus_pair_fraction','seasonality']),
]
results=[]; influence=[]
for scale,km in enumerate([200,100]):
    active=np.ptp(sim[:,scale,:],axis=0)>1e-10
    for name,columns in specs:
        finite=np.isfinite(table[columns]).all(axis=1).to_numpy() & (table.species.to_numpy()>1)
        for subset,keep in [('all_defined',finite),('omit_burrow',finite&(table.structure!='foam_burrow').to_numpy()),('variable',finite&active)]:
            X=table.loc[keep,columns].to_numpy(float)
            if len(X)<=len(columns)+2:continue
            y=obs[scale,keep]
            for metric in ['signed','absolute']:
                vals=np.vstack([y,sim[:,scale,keep],cond[:,scale,keep]])
                if metric=='absolute':vals=np.abs(vals)
                r=partial(X,vals)
                p=(1+sum(r[1:5000]>=r[0]-1e-10))/5000
                pc=(1+sum(r[5000:]>=r[0]-1e-10))/5000
                raw=X.copy()
                if 'species' in columns:raw[:,columns.index('species')]=np.log(raw[:,columns.index('species')])
                rm0,rm1=loo(raw,vals[0])
                results.append([km,name,subset,metric,len(X),r[0],p,pc,rm0,rm1])
                if name=='primary' and subset=='all_defined' and metric=='signed':
                    for k,label in enumerate(table.structure[keep]):
                        ii=np.arange(len(X))!=k
                        influence.append([km,label,partial(X[ii],vals[:1,ii])[0]])
pd.DataFrame(results,columns=['km','model','subset','metric','n','partial_rho','p_region','p_phy_climate_region','loo_rmse_controls','loo_rmse_overlap']).to_csv(out/'tests.csv',index=False)
pd.DataFrame(influence,columns=['km','excluded_structure','partial_rho']).to_csv(out/'leave_one_out.csv',index=False)
print(pd.DataFrame(results).to_string(index=False),flush=True)
