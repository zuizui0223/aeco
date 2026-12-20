"""Condition regional permutations on three measured features, preserving donors."""
from pathlib import Path
source=Path(__file__).with_name('fixed_pool.py')
exec(compile(source.read_text().split('rows=[]\ndetails=[]')[0],str(source),'exec'))
from scipy.cluster.hierarchy import linkage,cut_tree
from scipy.spatial.distance import squareform
from itertools import combinations
from math import factorial
out=Path('results/foam_mechanisms')
out.mkdir(exist_ok=True,parents=True)
ids=sorted(pool)
index={i:j for j,i in enumerate(ids)}
labels2=['foam_burrow','foam_depression']
cols=[labels.index(l) for l in labels2]
C=B[np.ix_(ids,cols)].astype(bool)
assert np.array_equal(C.sum(0),[18,18])
assert not (C[:,0]&C[:,1]).any()
rain=t.loc[ids,'seasonality_cv'].to_numpy()
assert np.isfinite(rain).all() and t.loc[ids,'rain_supported'].all()
maps={i:set(zip(d.x,d.y)) for i,d in cells.groupby('species')}
occ=[maps[names[i]] for i in ids]
overlap=np.eye(len(ids))
dist=np.zeros_like(overlap)
covered=np.array([i in matched for i in ids])
for i,j in combinations(range(len(ids)),2):
    overlap[i,j]=overlap[j,i]=len(occ[i]&occ[j])/len(occ[i]|occ[j])
    if covered[i] and covered[j]:
        a,b=tree[names[ids[i]]],tree[names[ids[j]]]
        dist[i,j]=dist[j,i]=sum(a[k] for k in a.keys()-b.keys())+sum(b[k] for k in b.keys()-a.keys())
    else:dist[i,j]=dist[j,i]=np.nan
def metric(mask):
    i,j=np.triu_indices(mask.sum(),1)
    p=dist[np.ix_(mask,mask)][i,j]
    o=overlap[np.ix_(mask,mask)][i,j]
    r=rain[mask]
    return np.array([np.nanmean(p),o.mean(),r.mean(),np.abs(r[i]-r[j]).mean()])
metrics=['patristic_distance','range_jaccard','seasonality_mean','seasonality_pair_difference']
observed=np.array([metric(C[:,j]) for j in range(2)])
rng=np.random.default_rng(49001)
# The pseudo-carrier sets are diagnostic references only. The actual scoring always uses B.
gp=[np.array([index[i] for i in g]) for g in G]
null=[]
for _ in range(4999):
    shuffled=C.copy()
    for g in gp:shuffled[g]=C[rng.permutation(g)]
    null.append([metric(shuffled[:,j]) for j in range(2)])
null=np.array(null)
rows=[]
for k,m in enumerate(metrics):
    x=null[:,0,k]-null[:,1,k]
    obs=observed[0,k]-observed[1,k]
    valid=x[np.isfinite(x)]
    p=(1+sum(abs(valid-valid.mean())>=abs(obs-valid.mean())-1e-12))/(1+len(valid))
    rows.append([m,*observed[:,k],obs,valid.mean(),p,len(valid)])
pd.DataFrame(rows,columns=['metric','burrow','depression','difference','null_mean_difference','two_sided_p','valid_draws']).to_csv(out/'carrier_metrics.csv',index=False)
d=t.loc[np.array(ids)[C.any(1)],['species','genus','family_as_used','dominant_region','seasonality_cv','range_bin','portfolio']].copy()
d['tree_matched']=d.index.isin(matched)
d['range_cells']=[len(maps[s]) for s in d.species]
d.to_csv(out/'carriers.csv',index=False)
# Split each original stratum by three features. Phylogenetic and range
# clusters use average-linkage; missing tree tips are separate singletons.
# Two clusters per feature for groups >=4, and a median rainfall split.
def cluster(matrix,k):
    if len(matrix)<=1 or k==1:return np.zeros(len(matrix),int)
    return cut_tree(linkage(squareform(matrix,checks=True),method='average'),n_clusters=k).ravel()
def strata(kmax):
    features=[]
    for g in gp:
        n=len(g)
        k=min(kmax,max(1,n//3))
        phy=np.arange(n)+n
        good=np.flatnonzero(covered[g])
        if len(good):
            phy[good]=cluster(dist[np.ix_(g[good],g[good])],min(k,len(good)))
        geo=cluster(1-overlap[np.ix_(g,g)],k)
        climate=np.floor(pd.Series(rain[g]).rank(method='average').to_numpy().clip(1,n)*k/(n+1)).astype(int)
        features.append(np.stack([phy,geo,climate],axis=1))
    return features
predict=model(set())
obs=W@base[:,cols]
assert np.allclose(obs[:,0],[.035013376921,.035099495418])
assert np.allclose(obs[:,1],[.006301055666,.000593169864])
records=[]; allocation=[]
for kmax in [2,3]:
    features=strata(kmax)
    means={}
    for mask in range(8):
        bits=[j for j in range(3) if mask&(1<<j)]
        subgroup=[]
        for g,f in zip(G,features):
            bins={}
            for i,row in zip(g,f):bins.setdefault(tuple(row[bits]),[]).append(i)
            subgroup.extend(np.array(v) for v in bins.values() if len(set(reg[v]))>1)
        # Only exchange labels inside a block; all original regional sizes remain fixed.
        mobile=sum(len(v) for v in subgroup)
        repeat_rng=np.random.default_rng(48031)
        draws=[]
        for _ in range(1999):
            r=reg.copy()
            for v in subgroup:r[v]=repeat_rng.permutation(reg[v])
            draws.append(W@predict(r)[:,cols])
        draws=np.array(draws)
        delta=draws[:,:,0]-draws[:,:,1]
        means[mask]=delta.mean(0)
        for j,km in enumerate([200,100]):
            effect=obs[j,0]-obs[j,1]
            x=delta[:,j]
            records.append([kmax,mask,km,mobile,len(subgroup),effect,x.mean(),effect-x.mean(),np.quantile(x,.025),np.quantile(x,.975),(1+sum(x>=effect-1e-12))/2000,draws[:,j,0].mean(),draws[:,j,1].mean()])
    for feature,name in enumerate(['phylogeny','overlap','seasonality']):
        v=np.zeros(2)
        for mask in range(8):
            if mask&(1<<feature):continue
            n=mask.bit_count()
            v+=(means[mask|(1<<feature)]-means[mask])*factorial(n)*factorial(2-n)/6
        for j,km in enumerate([200,100]):
            allocation.append([kmax,km,name,v[j]])
    for j,km in enumerate([200,100]):
        allocation.extend([[kmax,km,'unconditional_mean',means[0][j]],[kmax,km,'residual',obs[j,0]-obs[j,1]-means[7][j]]])
pd.DataFrame(records,columns=['max_clusters','mask','km','mobile_species','exchange_blocks','observed_gap','conditional_mean','residual','q025','q975','upper_p','mean_burrow','mean_depression']).to_csv(out/'conditional.csv',index=False)
pd.DataFrame(allocation,columns=['max_clusters','km','component','gap']).to_csv(out/'allocation.csv',index=False)
