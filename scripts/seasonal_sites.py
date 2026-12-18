"""Range intersection climate and documented nest placement. Run at repository root."""
from displacement import paths
from pathlib import Path
import numpy as np
import pandas as pd
from itertools import combinations
from hashlib import sha256
out=Path('results/seasonal_sites')
out.mkdir(exist_ok=True,parents=True)
for f,h in [('climate.csv','5bd002c529a2a173d4bb3270073427351216a2ac58b08386d18eda029a48610e'),('rain.csv','992512548d0224d941907bdb3a8620a1c1b4fc1935ffeb6b3837e7c9fca88b39'),('consensus.tre','5468a97e294f1ea8693bf9abbd85c5b81485de91bd95b835a1da42d5ec16bdf2')]:
    assert sha256(Path(f).read_bytes()).hexdigest()==h
tree=paths(Path('consensus.tre').read_text())
t=pd.read_csv('rain.csv').query('built_n>0 and rain_supported').set_index('species')
t=t[t.index.isin(tree)]
assert len(t)==409
def labels(s):
    return set(s.split(';'))-{'no_documented_external_construction'}
def place(s):
    return s.replace('nonfroth_constructed_','').replace('foam_','').replace('bubble_','').replace('constructed_leaf','leaf').replace('leaf_branch','leaf')
traits=t.portfolio.map(labels).to_dict()
sites={k:set(map(place,v)) for k,v in traits.items()}
assert all(sites.values())
def delta(a,b):
    return 1-len(a&b)/len(a|b)
cells=pd.read_csv('cells.csv.gz')
assert not cells.duplicated().any()
occ={s:set(zip(z.x,z.y)) for s,z in cells.groupby('species') if s in sites}
cl=pd.read_csv('climate.csv').set_index(['x','y'])
assert cl.index.is_unique
clim={(x,y):(np.cos(np.radians(y)),mm,cv,abs(y),int((x+180)//20)*10+int((y+90)//20),lon,lat) for (x,y),(mm,cv,lon,lat) in cl.iterrows() if mm>0 and cv>=0}
fam=t.family_as_used.to_dict()
gen=t.genus.to_dict()
flag=lambda s:gen[s]=='Rhombophryne' or s in ['Rhacophorus arboreus','Rhacophorus schlegelii']
tips={k:sum(tree[k].values()) for k in sites}
def phy(i,j):
    return np.log1p(tips[i]+tips[j]-2*sum(tree[i][k] for k in tree[i].keys()&tree[j].keys()))
v=pd.read_csv('local/main.csv')
near=set(zip(v.i[v.a10>0],v.j[v.a10>0]))
rows=[]
for i,j in combinations(sorted(sites),2):
    shared=occ[i]&occ[j]
    if not shared:continue
    a=np.array([clim[k] for k in sorted(shared) if k in clim])
    if len(a)<.9*len(shared):continue
    mm,cv,lat=np.average(a[:,1:4],weights=a[:,0],axis=0)
    block=np.bincount(a[:,4].astype(int),weights=a[:,0]).argmax()
    rows.append(dict(i=i,j=j,genus=gen[i] if gen[i]==gen[j] else '',family=fam[i] if fam[i]==fam[j] else '',fp='|'.join(sorted([fam[i],fam[j]])),site=delta(sites[i],sites[j]),arch=delta(traits[i],traits[j]),phy=phy(i,j),rain=np.log(mm),cv=cv,lat=lat,block=block,n=len(shared),pixels=len(set(map(tuple,a[:,5:]))),area=np.log(len(shared)),jac=len(shared)/len(occ[i]|occ[j]),clean=not(flag(i) or flag(j)),foam=all(s.startswith('foam_') for s in traits[i]|traits[j]),voucher=(i,j) in near))
d=pd.DataFrame(rows)
d.to_csv(out/'pairs.csv',index=False)
z=d[d.clean & (d.genus!='')]
print(len(d),len(d[d.clean]),len(z))
print(z.groupby('genus').site.agg(['size','mean','nunique']).query('size>=3'))

# Common species permutations preserve dependence across all pairs.
pool=d[d.clean].copy()
ids=sorted(set(pool.i)|set(pool.j))
lut={s:k for k,s in enumerate(ids)}
D=np.array([[delta(sites[i],sites[j]) for j in ids] for i in ids])
rng=np.random.default_rng(241218)
B=4999
maps={k:np.tile(np.arange(len(ids)),(B+1,1)) for k in ['genus','sister']}
switches=[]
for g in sorted(set(gen[s] for s in ids)):
    group=[lut[s] for s in ids if gen[s]==g]
    maps['genus'][1:,group]=np.array(group)[rng.random((B,len(group))).argsort(axis=1)]
    used=set()
    for dist,i,j in sorted((phy(ids[i],ids[j]),i,j) for i,j in combinations(group,2)):
        if i in used or j in used:continue
        used.update((i,j))
        if D[i,j]==0:continue
        switches.append((i,j))
        idx=np.where(rng.integers(2,size=B))[0]+1
        maps['sister'][idx,i],maps['sister'][idx,j]=j,i
print('switches',len(switches))
scores=[]
los=[]
pool=pool.reset_index(drop=True)
Z=pool[pool.genus!='']
info=Z[Z.groupby('genus').site.transform('nunique')>1]
def estimate(z,group,mode):
    y=z.site.to_numpy()
    C=pd.get_dummies(z[group],dtype=float).values
    if mode!='basic':
        C=np.c_[C,z[['phy','rain','lat','area','jac']]]
    if mode in ['regional','species']:
        C=np.c_[C,pd.get_dummies(z.block,dtype=float).values]
    if mode=='species':
        names,ix=np.unique(np.r_[z.i,z.j],return_inverse=True)
        a,b=ix.reshape(2,-1)
        C=np.c_[C,np.eye(len(names))[a]+np.eye(len(names))[b]]
    x=z.cv.values*10
    r=x-C@np.linalg.lstsq(C,x,rcond=1e-10)[0]
    assert r@r>1e-7
    w=r/(r@r)
    return w@y,w
frames=[('world',pool,'fp'),('family',pool[pool.family!=''],'family'),('genus',Z,'genus'),('variable',info,'genus'),('foam',Z[Z.foam],'genus'),('voucher',Z[Z.voucher],'genus'),('two_pixels',Z[Z.pixels>=2],'genus')]
weights=[]
for name,z,group in frames:
    for mode in ['basic','adjusted','regional','species']:
        beta,w=estimate(z,group,mode)
        vec=np.zeros(len(pool))
        vec[z.index]=w
        weights.append(vec)
        scores.append(dict(frame=name,model=mode,pairs=len(z),species=len(set(z.i)|set(z.j)),groups=z[group].nunique(),blocks=z.block.nunique(),slope=beta))
        if name in ['genus','variable'] and mode in ['adjusted','species']:
            for key in ['genus','block']:
                for k in sorted(z[key].unique()):
                    sub=z[z[key]!=k]
                    los.append(dict(frame=name,model=mode,omit=key,value=k,slope=estimate(sub,group,mode)[0]))
W=np.array(weights).T
res=pd.DataFrame(scores)
for name,P in maps.items():
    a=pool.i.map(lut).values
    b=pool.j.map(lut).values
    dist=np.vstack([D[p[:,a],p[:,b]]@W for p in np.array_split(P,50)])
    assert np.allclose(dist[0],res.slope)
    res[name+'_mean']=dist[1:].mean(0)
    res[name+'_upper']=(dist>=dist[0]-1e-10).mean(0)
    res[name+'_lower']=(dist<=dist[0]+1e-10).mean(0)
res.to_csv(out/'summary.csv',index=False)
pd.DataFrame(los).to_csv(out/'deletions.csv',index=False)
print(res[['frame','model','pairs','species','groups','blocks','slope','genus_upper','sister_upper']].round(4).to_string(index=False))

# Complementary regional estimand. One entry per shared climate pixel and dyad.
entries=[]
for ix,i,j,g in Z[['i','j','genus']].itertuples():
    values={(clim[k][5],clim[k][6]):clim[k][1:3] for k in occ[i]&occ[j] if k in clim}
    for (lon,lat),(mm,cv) in sorted(values.items()):
        entries.append((ix,g,lon,lat,np.log(mm),cv))
e=pd.DataFrame(entries,columns=['pair','genus','lon','lat','rain','cv'])
e['block']=(e.lon//20)*10+(e.lat+90)//20
e['count']=e.groupby(['lon','lat']).pair.transform('size')
e['phy']=pool.phy.reindex(e.pair).values
e['jac']=pool.jac.reindex(e.pair).values
e['abs_lat']=abs(e.lat)
e['outcome']=pool.site.reindex(e.pair).values
e.groupby(['lon','lat']).agg(pairs=('pair','size'),mean_site_distance=('outcome','mean'),cv=('cv','first')).to_csv(out/'pixels.csv')
grid=[]
for key,u in [('all',e),('variable',e[e.genus.isin(info.genus)])]:
    w=1/np.sqrt(u.groupby(['lon','lat']).pair.transform('size').values)
    for regional in [False,True]:
        C=np.c_[pd.get_dummies(u.genus,dtype=float).values,u[['phy','rain','abs_lat','jac']]]
        if regional:C=np.c_[C,pd.get_dummies(u.block,dtype=float).values]
        C=C*w[:,None]
        x=u.cv.values*10*w
        r=x-C@np.linalg.lstsq(C,x,rcond=1e-10)[0]
        h=np.bincount(u.pair,weights=r*w/(r@r),minlength=len(pool))
        result=dict(frame=key,regional=regional,pixels=u.groupby(['lon','lat']).ngroups,entries=len(u),slope=h@pool.site.values)
        for name,P in maps.items():
            a=Z.i.map(lut).values
            b=Z.j.map(lut).values
            dist=D[P[:,a],P[:,b]]@h[Z.index]
            assert np.isclose(dist[0],result['slope'])
            result[name+'_upper']=(dist>=dist[0]-1e-10).mean()
        grid.append(result)
pd.DataFrame(grid).to_csv(out/'grid.csv',index=False)
