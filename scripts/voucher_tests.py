"""Reproduce the paired local-buffer tests using the screened exposure artifact."""
from seasonal_sites import pool, D, lut, switches, maps
import pandas as pd
import numpy as np
from pathlib import Path
out=Path('results/voucher_tests')
out.mkdir(exist_ok=True,parents=True)
v=pool[pool.voucher].copy()
raw=pd.read_csv('buffers/exposures.csv')
d=raw.merge(v,validate='many_to_one',on=['i','j'])
assert len(raw)==len(d) and not d.duplicated(['i','j','radius','quality']).any()
assert len(d[d.quality=='main'])==339
assert d.div8.dropna().between(-1e-9,.875001).all()
assert (d.div8.dropna()+1e-9>=d.div3.dropna()).all()
d['pair']=d.i+'|'+d.j
d['logha']=np.log1p(d.ha)
d['effort']=np.log(d.nmean)
common=set(d[(d.quality=='main') & d.div8.notna()].groupby('pair').size().loc[lambda x:x==3].index)
records=[]
deletions=[]
support=[]
def fit(z,term,mode):
    C=pd.get_dummies(z.genus,dtype=float).values
    C=np.c_[C,z[['logha','phy','rain','cv','area','jac','lat','effort']]]
    if mode in ['region','species']:
        C=np.c_[C,pd.get_dummies(z.block,dtype=float).values]
    if mode=='species':
        names,ix=np.unique(np.r_[z.i,z.j],return_inverse=True)
        a,b=ix.reshape(2,-1)
        C=np.c_[C,np.eye(len(names))[a]+np.eye(len(names))[b]]
    x=z[term].values*10
    r=x-C@np.linalg.lstsq(C,x,rcond=1e-10)[0]
    if r@r<1e-7 or len(z)-np.linalg.matrix_rank(C)-1<5:return None
    return r/(r@r)
def test(z,key,radius,omit=''):
    a,b=z.i.map(lut).values,z.j.map(lut).values
    ids=set(a)|set(b)
    active=[(i,j) for i,j in switches if {i,j}&ids]
    P=np.tile(np.arange(len(lut)),(2**len(active),1))
    for k,(i,j) in enumerate(active):
        m=(np.arange(len(P))>>k)&1==1
        P[m,i],P[m,j]=j,i
    Y=D[P[:,a],P[:,b]]
    assert np.allclose(Y[0],z.site.values)
    U=maps['genus']
    G=D[U[:,a],U[:,b]]
    for term in (['div8'] if omit else ['div8','div3']):
        for mode in ['base','region','species']:
            h=fit(z,term,mode)
            res=dict(frame=key,radius=radius,term=term,model=mode,omit=omit,pairs=len(z),species=len(ids),genera=z.genus.nunique(),states=len(Y))
            if h is not None:
                y=Y@h
                res.update(beta=y[0],matched_mean=y.mean(),upper=np.mean(y>=y[0]-1e-10),lower=np.mean(y<=y[0]+1e-10),genus_upper=np.mean(G@h>=y[0]-1e-10))
            (deletions if omit else records).append(res)
for (key,r),z in d.groupby(['quality','radius']):
    wet=z.dropna(subset=['div8'])
    support.append(dict(frame=key,radius=r,available=len(z),wet=len(wet),median_ha=z.ha.median(),median_div8=wet.div8.median(),n_unique_div8=wet.div8.nunique()))
    if len(wet)<3:continue
    test(wet,key,r)
    if key=='main':
        for label,u in [('common',wet[wet.pair.isin(common)]),('replicated',wet[wet.wetmin>=2])]:
            if len(u)>=3:test(u,label,r)
        for k in sorted(wet.genus.unique()):
            test(wet[wet.genus!=k],key,r,k)
R=pd.DataFrame(records)
R.to_csv(out/'summary.csv',index=False)
pd.DataFrame(deletions).to_csv(out/'deletions.csv',index=False)
pd.DataFrame(support).to_csv(out/'support.csv',index=False)
print(pd.DataFrame(support))
print(R.query("frame=='main' and term=='div8'").to_string(index=False))
