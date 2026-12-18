"""Fixed-margin test of reported breeding synchrony by foam placement."""
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd
from displacement import pairs

out=Path('results/placement')
out.mkdir(exist_ok=True,parents=True)
rng=np.random.default_rng(181226)
N=9999

def sample(A,n):
    # Count completions of the remaining labelled months. Group draws by state.
    nr,nc=A.shape
    total=A.sum(0)
    opts=[list(combinations(range(nr),int(b))) for b in total]
    def children(k,r):
        for take in opts[k]:
            s=tuple(int(a)-(i in take) for i,a in enumerate(r))
            if min(s)>=0 and max(s)<=nc-k-1:
                yield s,take
    @lru_cache(None)
    def count(k,r):
        if k==nc:return int(not any(r))
        return sum(count(k+1,s) for s,_ in children(k,r))
    root=tuple(A.sum(1))
    ways=count(0,root)
    assert ways>0
    X=np.zeros((n,nr,nc),dtype=np.int8)
    states={root:np.arange(n)}
    for k in range(nc):
        nxt={}
        for r,idx in states.items():
            choices=[(s,t,count(k+1,s)) for s,t in children(k,r) if count(k+1,s)]
            weights=np.array([v for s,t,v in choices],float)
            codes=rng.choice(len(choices),size=len(idx),p=weights/weights.sum())
            for j,(s,t,v) in enumerate(choices):
                use=idx[codes==j]
                if not len(use):continue
                nxt.setdefault(s,[]).append(use)
                for row in t:X[use,row,k]=1
        states={s:np.concatenate(v) for s,v in nxt.items()}
    assert (X.sum(1)==total).all() and (X.sum(2)==A.sum(1)).all()
    return X,ways

def overlap(a):
    both=(a[:,:,None,:]*a[:,None,:,:]).sum(-1)
    total=a.sum(-1)
    return both/(total[:,:,None]+total[:,None,:]-both)

assert sample(np.eye(3,dtype=int),100)[1]==6
d=pd.read_csv('results/local_breeding/local_calendars.csv')
c=pd.read_csv('local/calendar.csv',dtype=str,keep_default_na=False)
d=d.merge(pd.DataFrame(pairs()),validate='many_to_one',on=['i','j'],suffixes=('','_check'))
assert np.allclose(d.mismatch,d.mismatch_check)
t=pd.read_csv('rain.csv').set_index('species').portfolio
d['block']=d.study+'_'+d.site+'_'+d.genus
d=d[d.groupby('block').i.transform('size')>=3].sort_values('block').reset_index(drop=True)
d['burrow']=(d.i.map(t).eq('foam_burrow')!=d.j.map(t).eq('foam_burrow')).astype(float)
d['surface']=d.mismatch-d.burrow
assert (d.surface>=0).all()
assert all(all(x.startswith('foam_') for x in t[s].split(';')) for s in set(d.i)|set(d.j))
draws=[]
rot=[]
phase=np.random.default_rng(181227)
audit=[]
for key,z in d.groupby('block'):
    row=z.iloc[0]
    names=sorted(set(z.i)|set(z.j))
    q=c[(c.study==row.study)&(c.municipality==row.site)]
    A=np.array([np.max([[int(a) for a in v] for v in q[q.taxon==s].months],axis=0) for s in names])
    a,b=[np.array([names.index(s) for s in z[k]]) for k in ['i','j']]
    X,ways=sample(A,N)
    J=overlap(np.concatenate([A[None],X]))[:,a,b]
    assert np.allclose(J[0],z.local_time)
    draws.append(J)
    shift=phase.integers(0,12,(N+1,len(A),1))
    shift[0]=0
    R=np.take_along_axis(A[None,:,:],(np.arange(12)-shift)%12,axis=2)
    rot.append(overlap(R)[:,a,b])
    audit.append(dict(block=key,species=len(names),pairs=len(z),matrices=ways,burrow_pairs=int(z.burrow.sum()),variable_placement=z.mismatch.nunique()>1,variable_overlap_null=int((J[1:].std(0)>1e-9).sum())))
pd.DataFrame(audit).to_csv(out/'blocks.csv',index=False)
Y=np.hstack(draws)
results=[]
def fit(z,label):
    z=z[z.groupby('block').i.transform('size')>=2]
    ids,code=np.unique(np.r_[z.i,z.j],return_inverse=True)
    a,b=code.reshape(2,-1)
    species=np.eye(len(ids))[a]+np.eye(len(ids))[b]
    B=pd.get_dummies(z.block,dtype=float).values
    w=1/np.sqrt(z.groupby('block').i.transform('size').values)
    for mode in ['block','adjusted','species']:
        C=B
        if mode!='block':C=np.c_[C,z[['phylo','rain','season','space','size','jaccard']]]
        if mode=='species':C=np.c_[C,species]
        for term in ['mismatch','burrow','surface']:
            Z=C
            if term!='mismatch':Z=np.c_[C,z['surface' if term=='burrow' else 'burrow']]
            Z=Z*w[:,None]
            x=z[term].values*w
            r=x-Z@np.linalg.lstsq(Z,x,rcond=None)[0]
            if r@r<1e-9:continue
            val=Y[:,z.index]@(r*w/(r@r))
            null=val[1:]
            results.append(dict(frame=label,model=mode,term=term,blocks=z.block.nunique(),species=len(ids),pairs=z.groupby(['i','j']).ngroups,reports=len(z),slope=val[0],null=null.mean(),excess=val[0]-null.mean(),upper=(1+sum(null>=val[0]-1e-10))/(N+1),lower=(1+sum(null<=val[0]+1e-10))/(N+1)))
def replay(Y,design):
    # Refit the v0.5 response direction on every randomized calendar.
    for label,z in [('all',d),('voucher',d[d.near==1]),('Leptodactylus',d[d.genus=='Leptodactylus'])]:
        ids,code=np.unique(np.r_[z.i,z.j],return_inverse=True)
        a,b=code.reshape(2,-1)
        S=np.eye(len(ids))[a]+np.eye(len(ids))[b]
        B=pd.get_dummies(z.block,dtype=float).values
        w=1/np.sqrt(z.groupby('block').i.transform('size').values)
        for mode in ['block','adjusted','species']:
            C=B
            if mode!='block':C=np.c_[C,z[['phylo','rain','season','space','size','jaccard']]]
            if mode=='species':C=np.c_[C,S]
            C=C*w[:,None]
            P=np.eye(len(z))-C@np.linalg.pinv(C)
            X=(Y[:,z.index]*w)@P
            val=X@(z.mismatch.values*w)/(X**2).sum(1)
            assert np.isfinite(val).all()
            if label=='all' and mode=='adjusted':assert abs(val[0]-.644453)<1e-5
            checks.append(dict(design=design,frame=label,model=mode,slope=val[0],null=val[1:].mean(),upper=np.mean(val>=val[0]-1e-10)))
checks=[]
replay(Y,'fixed_margins')
replay(np.hstack(rot),'circular')
pd.DataFrame(checks).to_csv(out/'replay.csv',index=False)
fit(d,'all')
fit(d[d.near==1],'voucher')
fit(d[d.genus=='Leptodactylus'],'Leptodactylus')
for s in sorted(set(d.i)|set(d.j)):fit(d[(d.i!=s)&(d.j!=s)],'omit_'+s)
for s in d.study.unique():fit(d[d.study!=s],'drop_'+s)
pd.DataFrame(results).to_csv(out/'tests.csv',index=False)
print(pd.DataFrame(results).head(18).round(4).to_string(index=False))
