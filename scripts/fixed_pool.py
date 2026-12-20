"""Fixed donor sets, local recipients masked only. Uses PR44 exact kernels."""
from pathlib import Path
src=Path(__file__).with_name('lineage.py')
exec(compile(src.read_text().split('rows=[]')[0],str(src),'exec'))
out=Path('results/fixed_pool')
out.mkdir(parents=True,exist_ok=True)
assert len(uncertain)==31
t.loc[sorted(uncertain),['species','portfolio']].to_csv(out/'excluded.csv',index=False)
pool=allids-uncertain
G=[sorted(g-uncertain) for g in groups if g-uncertain]
blocks=np.array(blocks)
old=W.copy()
W[:]=0
eligible=A[sorted(pool)].sum(0)>=2
for j in range(2):
    ix=eligible&(old[j]>0)
    u,cnt=np.unique(blocks[ix],return_counts=True)
    W[j,ix]=[1/len(u)/dict(zip(u,cnt))[b] for b in blocks[ix]]
assert np.allclose(W.sum(1),1)
print('grids',(W>0).sum(1))
raw=calc(uncertain)[0]
assert np.allclose(old@raw.sum(1),[.04562742327888486,.038861321260029016])
# Retain n, k and regional composition of each donor group even for masked recipients.
# Precompute exact random subdivision kernels by local m and observed h.
def model(drop):
    a=np.ones_like(raw)
    b=a.copy()
    parts=[]
    for g in G:
        ids=np.array(g)
        X=A[ids].copy()
        X[np.isin(ids,list(drop))]=0
        loc=np.flatnonzero(X.any(0))
        if not len(loc):continue
        X=X[:,loc]
        cats=np.flatnonzero(B[ids].any(0))
        Y=B[np.ix_(ids,cats)]
        ix=np.ix_(loc,cats)
        z=reg[ids]
        sizes=tuple(sorted(Counter(z).values()))
        if len(sizes)==1 or (Y==Y[0]).all():
            # identical regional and random factors
            v=np.array([[miss(len(g),int(k),m) for k in Y.sum(0)] for m in range(X.sum(0).max()+1)])[X.sum(0)]
            a[ix]*=v
            b[ix]*=v
            continue
        m=X.sum(0)
        h=X.T@Y
        v=np.array([[reference(sizes,int(mm),int(k),int(h[l,j])) for j,k in enumerate(Y.sum(0))] for l,mm in enumerate(m)])
        b[ix]*=v
        parts.append((ids,ix,X,Y))
    def apply(region):
        r=a.copy()
        for ids,ix,X,Y in parts:
            z=region[ids]
            v=np.ones((X.shape[1],Y.shape[1]))
            for lab in np.unique(z):
                idx=z==lab
                n=int(idx.sum())
                mm=X[idx].sum(0)
                kk=Y[idx].sum(0)
                v*=lookup(n)[mm[:,None],kk]
            r[ix]*=v
        return r-b
    return apply
@lru_cache(None)
def lookup(n):
    return np.array([[miss(n,k,m) for k in range(n+1)] for m in range(n+1)])
base=model(set())(reg)
assert np.allclose(raw,base)
rows=[]
details=[]
tests={'global':model(set())}
members=[]
extra=[('joint','pair',frozenset(t.index[t.genus.isin(['Lithodytes','Engystomops'])]))]
for kind,name,q in taxa+extra:
    q=q&pool
    if not q or q==pool:continue
    f=model(q)
    loss=base-f(reg)
    hit=A[sorted(q)].any(0)
    assert np.allclose(loss[~hit],0)
    if kind=='branch':
        members.extend((name,names[i]) for i in sorted(q))
    d=t.loc[sorted(q)]
    counts=d.dominant_region.value_counts()
    row=dict(kind=kind,name=name,n=len(q),region=counts.index[0],fraction=counts.iloc[0]/len(q))
    if name in ['Leptodactylus','Leptodactylidae','Microhylidae','6992','Engystomops','Lithodytes','pair','Adenomera']:
        tests[name]=f
    for j,km in enumerate([200,100]):
        value=score(loss)[j]
        row.update({f'full{km}':score(base)[j],f'loss{km}':value,f'remain{km}':score(base)[j]-value})
        if abs(value)>.001:
            for block in np.unique(blocks[(W[j]>0)&hit]):
                m=blocks==block
                for lab,v in zip(labels,W[j,m]@loss[m]):
                    if abs(v)>1e-10:details.append([kind,name,km,block,lab,v])
    rows.append(row)
r=pd.DataFrame(rows)
r.to_csv(out/'ranking.csv',index=False)
pd.DataFrame(members,columns=['branch','species']).to_csv(out/'members.csv',index=False)
pd.DataFrame(details,columns=['kind','name','km','block','type','loss']).to_csv(out/'local.csv',index=False)
for k,d in r.groupby('kind'):print(k,len(d),d.nlargest(5,'loss200').to_string(index=False))
# Same region permutation for all masks. One-sided upper tails, exploratory.
rng=np.random.default_rng(4627)
def score(v):
    full=W@v.sum(1)
    return np.r_[full,full-W@v[:,labels.index('foam_insect_mound')]]
def contrasts(z):
    whole=score(tests['global'](z))
    return np.array([whole if key=='global' else whole-score(f(z)) for key,f in tests.items()])
obs=contrasts(reg)
draws=[]
for rep in range(999):
    z=reg.copy()
    for g in G:z[g]=rng.permutation(reg[g])
    draws.append(contrasts(z))
draws=np.array(draws)
res=[]
for i,key in enumerate(tests):
    for j,km in enumerate([200,100,200,100]):
        x=draws[:,i,j]
        res.append(['all' if j<2 else 'omit_mound',key,km,int((W[j%2]>0).sum()),obs[i,j],x.mean(),x.std(),(1+sum(x>=obs[i,j]-1e-10))/1000])
p=pd.DataFrame(res,columns=['metric','name','km','cells','observed','null_mean','sd','upper'])
print(p.to_string(index=False))
p.to_csv(out/'tests.csv',index=False)
