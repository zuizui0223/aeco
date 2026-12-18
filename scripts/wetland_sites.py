"""Run at repository root. Importing seasonal_sites rebuilds the frozen baseline."""
from seasonal_sites import pool, occ, lut, maps, D
from pathlib import Path
import numpy as np
import pandas as pd
out=Path('results/wetland_sites')
out.mkdir(exist_ok=True,parents=True)
codes=[12,13,20,21,6,1,3,4]
water=np.stack([np.load(f'water/c{k}.npy') for k in codes],axis=2)
assert water.shape==(280,720,8) and np.isfinite(water).all() and water.min()>=0
records=[]
for i,j in zip(pool.i,pool.j):
    x,y=np.array(sorted(occ[i]&occ[j])).T
    row=np.rint((83.75-y)*2).astype(int)
    col=np.rint((x+179.75)*2).astype(int)
    assert min(row)>=0 and max(row)<280 and min(col)>=0 and max(col)<720
    ha=water[row,col].sum(0)
    area=100*6371**2*np.radians(.5)*np.sum(np.sin(np.radians(y+.25))-np.sin(np.radians(y-.25)))
    assert 0<=ha.sum()/area<1.05
    seasonal=ha[:2].sum()
    ephemeral=ha[2:4].sum()
    permanent=ha[4:].sum()
    total=seasonal+ephemeral+permanent
    records.append(dict(seasonal=seasonal/area,ephemeral=ephemeral/area,permanent=permanent/area,
                        other=ha[4]/area,total=total/area,share=(seasonal+ephemeral)/total if total else np.nan))
p=pool.join(pd.DataFrame(records))
assert len(p)==4248
for t in ['seasonal','ephemeral','permanent','other','total']:
    p[t]=np.log1p(p[t]*10000)
z=p[p.genus!='']
v=z[z.groupby('genus').site.transform('nunique')>1]
rows=[]
weights=[]
def fit(d,group,terms,mode):
    C=pd.get_dummies(d[group],dtype=float).values
    C=np.c_[C,d[['phy','rain','cv','lat','area','jac']]]
    if mode in ('regional','species'):
        C=np.c_[C,pd.get_dummies(d.block,dtype=float).values]
    if mode=='species':
        ids,ix=np.unique(np.r_[d.i,d.j],return_inverse=True)
        a,b=ix.reshape(2,-1)
        C=np.c_[C,np.eye(len(ids))[a]+np.eye(len(ids))[b]]
    X=d[terms].values
    X=X-C@np.linalg.lstsq(C,X,rcond=1e-10)[0]
    assert np.linalg.matrix_rank(X)==len(terms)
    return np.linalg.pinv(X)
for label,d,group in [('world',p,'fp'),('family',p[p.family!=''],'family'),('genus',z,'genus'),('variable',v,'genus'),('voucher',z[z.voucher],'genus')]:
    for mode in ['adjusted','regional','species']:
        for terms in [['share','total'],['seasonal','ephemeral','permanent'],['seasonal','ephemeral','other']]:
            u=d.dropna(subset=terms)
            W=fit(u,group,terms,mode)
            for t,h in zip(terms,W):
                vec=np.zeros(len(p))
                vec[u.index]=h
                weights.append(vec)
                rows.append(dict(frame=label,mode=mode,control=terms[-1],term=t,pairs=len(u),species=len(set(u.i)|set(u.j)),positive=(u[t]>0).sum(),slope=h@u.site.values))
R=pd.DataFrame(rows)
a,b=p.i.map(lut).values,p.j.map(lut).values
for name,P in maps.items():
    dist=np.vstack([D[m[:,a],m[:,b]]@np.asarray(weights).T for m in np.array_split(P,50)])
    assert np.allclose(dist[0],R.slope)
    R[name+'_mean']=dist[1:].mean(0)
    R[name+'_upper']=(dist>=dist[0]-1e-10).mean(0)
    R[name+'_lower']=(dist<=dist[0]+1e-10).mean(0)
R.to_csv(out/'summary.csv',index=False)
L=[]
for col in ['genus','block']:
    for k in sorted(z[col].unique()):
        for terms in [['share','total'],['seasonal','ephemeral','permanent']]:
            u=z[z[col]!=k].dropna(subset=terms)
            for t,h in zip(terms,fit(u,'genus',terms,'adjusted')):
                L.append(dict(omit=col,key=k,term=t,slope=h@u.site.values))
pd.DataFrame(L).to_csv(out/'deletions.csv',index=False)
print(R.query("term=='share' or (frame=='genus' and control=='permanent')").round(4).to_string(index=False))
