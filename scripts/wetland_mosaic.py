"""Test area-adjusted water class diversity and spatial arrangement."""
from seasonal_sites import pool,occ,lut,maps,D,switches
from pathlib import Path
import numpy as np
import pandas as pd

out=Path('results/wetland_mosaic')
out.mkdir(parents=True,exist_ok=True)
water=np.stack([np.load(f'water/c{k}.npy') for k in [12,13,20,21,6,1,3,4]],axis=2)
assert water.shape==(280,720,8) and np.isfinite(water).all() and water.min()>=0
def simpson(x):
    p=x/x.sum()
    return 1-p@p

def features(i,j):
    cells=sorted(occ[i]&occ[j])
    x,y=np.asarray(cells).T
    r=((83.75-y)*2).astype(int)
    c=((x+179.75)*2).astype(int)
    assert min(r)>=0 and max(r)<280 and min(c)>=0 and max(c)<720
    a=water[r,c]
    sums=a.sum(0)
    total=sums.sum()
    assert total>0
    three=np.array([sums[:2].sum(),sums[2:4].sum(),sums[4:].sum()])
    valid=a.sum(1)>0
    idx={cells[h]:k for k,h in enumerate(np.flatnonzero(valid))}
    edges=[(k,idx[nb]) for (u,v),k in idx.items() for nb in [(u+.5,v),(u,v+.5)] if nb in idx]
    g=simpson(sums)
    q=a[valid]/a[valid].sum(1,keepdims=True)
    m=len(q)
    mix=np.nan
    if len(edges)>=4:
        l,h=np.array(edges).T
        observed=np.mean(np.sum((q[l]-q[h])**2,axis=1))
        expected=2*m/(m-1)*q.var(axis=0).sum()
        if expected>1e-10:mix=observed/expected-1
    p=sums[sums>0]/total
    return dict(logha=np.log(total),div=g,coarse=simpson(three),entropy=-sum(p*np.log(p)),mix=mix,edges=len(edges))
p=pool.join(pd.DataFrame(features(i,j) for i,j in zip(pool.i,pool.j)))
z=p[p.genus!='']
assert len(p)==4248 and len(z)==807 and len(switches)==16
def estimate(d,g,t,mode):
    C=np.c_[pd.get_dummies(d[g],dtype=float).values,d[['logha','phy','rain','cv','area','jac','lat']]]
    if t=='mix':C=np.c_[C,d['div'],np.log(d.edges)]
    if mode in ['region','species']:C=np.c_[C,pd.get_dummies(d.block,dtype=float).values]
    if mode=='species':
        names,ix=np.unique(np.r_[d.i,d.j],return_inverse=True)
        a,b=ix.reshape(2,-1)
        C=np.c_[C,np.eye(len(names))[a]+np.eye(len(names))[b]]
    x=d[t].to_numpy()*10
    r=x-C@np.linalg.lstsq(C,x,rcond=1e-10)[0]
    if r@r<=1e-7:raise ValueError("No residual variation")
    return r/(r@r)
rows=[]
weights=[]
for name,d,g in [('world',p,'fp'),('family',p[p.family!=''],'family'),('genus',z,'genus'),('variable',z[z.groupby('genus').site.transform('nunique')>1],'genus'),('voucher',z[z.voucher],'genus')]:
    for t in ['div','mix','coarse','entropy']:
        u=d.dropna(subset=[t])
        for mode in ['base','region','species']:
            w=estimate(u,g,t,mode)
            h=np.zeros(len(p))
            h[u.index]=w
            weights.append(h)
            rows.append(dict(frame=name,term=t,model=mode,pairs=len(u),species=len(set(u.i)|set(u.j)),slope=w@u.site.values))
R=pd.DataFrame(rows)
W=np.array(weights).T
a,b=p.i.map(lut).values,p.j.map(lut).values
states=np.arange(2**len(switches))
exact=np.tile(np.arange(len(lut),dtype=np.int16),(len(states),1))
for bit,(i,j) in enumerate(switches):
    take=(states>>bit)&1==1
    exact[take,i],exact[take,j]=j,i
for label,P in [('genus',maps['genus']),('matched',exact)]:
    dist=np.vstack([D[m[:,a],m[:,b]]@W for m in np.array_split(P,128)])
    assert np.allclose(dist[0],R.slope)
    R[label+'_null']=dist[1:].mean(0) if label=='genus' else dist.mean(0)
    R[label+'_upper']=(dist>=dist[0]-1e-10).mean(0)
    R[label+'_lower']=(dist<=dist[0]+1e-10).mean(0)
R.to_csv(out/'summary.csv',index=False)
L=[]
for key in ['genus','block']:
    for val in sorted(z[key].unique()):
        for t in ['div','mix']:
            u=z[z[key]!=val].dropna(subset=[t])
            L.append(dict(key=key,omit=val,term=t,slope=estimate(u,'genus',t,'base')@u.site.values))
pd.DataFrame(L).to_csv(out/'omissions.csv',index=False)
print(R.query("frame=='genus'").to_string(index=False))

# Post hoc checks of the voucher subset. Count distinct effective swaps.
V=z[z.voucher]
checks=[]
for key in ['genus','block','none']:
    for val in (sorted(V[key].unique()) if key!='none' else ['full']):
        u=V[V[key]!=val] if key!='none' else V
        members=set(u.i)|set(u.j)
        active=[(i,j) for i,j in switches if {i,j}&{lut[s] for s in members}]
        sub=np.tile(np.arange(len(lut)),(2**len(active),1))
        for k,(i,j) in enumerate(active):
            mask=(np.arange(len(sub))>>k)&1==1
            sub[mask,i],sub[mask,j]=j,i
        Y=D[sub[:,u.i.map(lut).values],sub[:,u.j.map(lut).values]]
        for t in ['div','coarse']:
            for mode in ['base','region','species']:
                try:
                    y=Y@estimate(u,'genus',t,mode)
                except ValueError as err:
                    if str(err)!='No residual variation' or key=='none':raise
                    checks.append(dict(key=key,omit=val,term=t,model=mode,pairs=len(u),states=len(Y),beta=np.nan,upper=np.nan))
                    continue
                tail=(y>=y[0]-1e-10).mean()
                if key=='none':
                    ref=R[(R.frame=='voucher')&(R.term==t)&(R.model==mode)].iloc[0]
                    assert np.isclose(ref.matched_upper,tail) and np.isclose(ref.slope,y[0])
                checks.append(dict(key=key,omit=val,term=t,model=mode,pairs=len(u),states=len(y),beta=y[0],upper=tail))
pd.DataFrame(checks).to_csv(out/'voucher_checks.csv',index=False)
