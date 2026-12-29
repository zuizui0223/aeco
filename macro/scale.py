"""Regional observed pool -> local multi-species detection grid.
Null preserves within-region species incidence frequencies, site richness,
and (strict variant) regional total pair counts by phylogenetic-distance bin.
Not a test of actual egg-microhabitat displacement.
"""
import hashlib,json,re
from pathlib import Path
from itertools import combinations
import numpy as np
import pandas as pd
D=Path('inputs/axes');O=Path('results/scale_filter');O.mkdir(parents=True,exist_ok=True)
pool=pd.read_csv(D/'species_axes.csv');assert len(pool)==pool.species.nunique()==408
assert hashlib.sha256((D/'species_axes.csv').read_bytes()).hexdigest()=='b7cf4431fea362ab1c07f25bc4d94ae4f27ce3422d2283d6c45d5c4024cef136'
P=pool.set_index('species').portfolio.to_dict()
tree=Path('inputs/displacement/consensus.tre').read_text().strip()
assert hashlib.sha256(Path('inputs/displacement/consensus.tre').read_bytes()).hexdigest()=='5468a97e294f1ea8693bf9abbd85c5b81485de91bd95b835a1da42d5ec16bdf2'
# Newick tree, node ancestry with branch lengths; internal labels ignored.
T=re.findall(r'[^(),:;\s]+|[(),:;]',tree); pos=0; path={}; par=[]; length=[]
def parse(parent):
 global pos
 node=len(par);par.append(parent);length.append(0.)
 if T[pos]=='(':
  pos+=1
  while True:
   parse(node)
   if T[pos]==')':pos+=1;break
   assert T[pos]==',';pos+=1
  if T[pos] not in (':',',',')',';'):pos+=1
 else:
  path[T[pos].replace('_',' ')]=node;pos+=1
 if T[pos]==':':pos+=1;length[node]=float(T[pos]);pos+=1
 return node
parse(-1);assert T[pos]==';'
def lineage(s):
 n=path[s];z={};d=0.
 while n>=0:z[n]=d;d+=length[n];n=par[n]
 return z
def distance(a,b):
 x,y=L[a],L[b];return min(x[k]+y[k] for k in x.keys()&y.keys())
L={s:lineage(s) for s in P if s in path}
G=np.random.default_rng(24731); BINS=[25,50,100,150,200]
def test(d,strict):
 species=sorted(set(d.species_a)|set(d.species_b));n=len(species);ix={s:i for i,s in enumerate(species)}
 ph=np.zeros((n,n));same=np.zeros((n,n),dtype=int)
 for a,b in combinations(range(n),2):
  ph[a,b]=ph[b,a]=distance(species[a],species[b]);same[a,b]=same[b,a]=int(P[species[a]]==P[species[b]])
 for row in d.itertuples():assert abs(ph[ix[row.species_a],ix[row.species_b]]-row.phy_distance)<1e-4
 bins=np.digitize(ph,BINS);nb=len(BINS)+1
 sites=[]
 for name,g in d.groupby('site'):
  s=set(g.species_a)|set(g.species_b)
  # Fully observed candidate cliques only.
  if len(g)!=len(s)*(len(s)-1)//2:continue
  sites.append(set(ix[a] for a in s))
 if len(sites)<2:return None
 orig=[s.copy() for s in sites]; m=len(sites)
 def counts(s):
  u=list(s);pairs=list(combinations(u,2))
  if not pairs:return np.zeros(nb,int),0
  a,b=np.array(pairs).T
  return np.bincount(bins[a,b],minlength=nb),int(same[a,b].sum())
 def summary(s):
  v=[counts(a) for a in s];return np.sum([x[0] for x in v],axis=0),sum(x[1] for x in v),float(np.mean([x[1]/(len(a)*(len(a)-1)/2) for a,x in zip(s,v)]))
 obsbin,obs,obs_site=summary(sites);total=int(obsbin.sum())
 initial_freq=np.bincount([a for s in sites for a in s],minlength=n)
 cache={frozenset(s):counts(s) for s in sites}
 def get(s):
  key=frozenset(s)
  if key not in cache:cache[key]=counts(s)
  return cache[key]
 accepted=0;attempts=0;changes=0
 def step():
  nonlocal accepted,attempts,changes
  i,j=G.integers(m,size=2)
  if i==j:return
  a,b=sites[i],sites[j];u=sorted(a-b);v=sorted(b-a)
  if not u or not v:return
  attempts+=1
  # Symmetric one-species exchange.
  x=int(G.choice(u));y=int(G.choice(v));c=(a-{x})|{y};e=(b-{y})|{x}
  if strict and not np.array_equal(get(a)[0]+get(b)[0],get(c)[0]+get(e)[0]):return
  accepted+=1;changes+=int(get(a)[1]+get(b)[1]!=get(c)[1]+get(e)[1]);sites[i],sites[j]=c,e
 samples=[];site_samples=[]
 for k in range(999+20):
  for _ in range(max(m,20)*2):step()
  if k>=20:
   v=[get(s) for s in sites]; z=np.sum([t[0] for t in v],axis=0); o=sum(t[1] for t in v); w=np.mean([t[1]/(len(s)*(len(s)-1)/2) for s,t in zip(sites,v)]); samples.append(o/total); site_samples.append(w)
   if strict:assert np.array_equal(z,obsbin)
 assert np.array_equal(np.bincount([a for s in sites for a in s],minlength=n),initial_freq)
 assert [len(s) for s in sites]==[len(s) for s in orig]
 a=np.array(samples);b=np.array(site_samples)
 def describe(q,v):
  rho=float(np.corrcoef(q[:-1],q[1:])[0,1]) if q.std()>1e-12 else np.nan
  return dict(observed=v,null_mean=float(q.mean()),null_sd=float(q.std()),lag1=rho,upper=(1+int((q>=v-1e-12).sum()))/(len(q)+1) if q.std()>1e-12 and changes>=100 and rho<.95 else None,lower=(1+int((q<=v+1e-12).sum()))/(len(q)+1) if q.std()>1e-12 and changes>=100 and rho<.95 else None)
 return dict(sites=m,species=n,incidences=total,attempts=attempts,accepted=accepted,stat_changes=changes,phy_bin_counts=json.dumps(obsbin.tolist()),**{'pair_'+k:v for k,v in describe(a,obs/total).items()},**{'site_'+k:v for k,v in describe(b,obs_site).items()})
rows=[]
for name in ['frog_month','forti_literature_month','forti_observation_month','anuraset_event']:
 d=pd.read_csv(D/f'{name}_all.csv')
 assert set(d.species_a)|set(d.species_b)<=set(P)
 for block,g in d.groupby('block'):
  for strict in [False,True]:
   z=test(g,strict)
   if z:
    rows.append(dict(dataset=name,block=block,strict=strict,**z));print(name,block,strict,z['pair_observed'],z['pair_null_mean'],z['accepted'],z['stat_changes'],flush=True)
R=pd.DataFrame(rows);R.to_csv(O/'regional_local.csv',index=False)
print(R.to_string(index=False))
# Direct egg records, distinct from the detection graph and never treated as
# matched microhabitat frequencies (development sample != availability survey).
E=pd.read_csv('macro/vietnam_eggs.csv')
assert set(E.species)<=set(P)
E['portfolio']=E.species.map(P);E['fixed_receiving_water']=E.species.map(pool.set_index('species').larva)
E['eligible']=E.shared_waterbody_verified & E.shared_window_verified & E.availability_verified
assert not E.eligible.any()
E.to_csv(O/'vietnam_egg_audit.csv',index=False)
pairs=[]
for (study,site,port),q in E.groupby(['study','locality','portfolio']):
 for a,b in combinations(q.itertuples(),2):
  pairs.append(dict(study=study,locality=site,portfolio=port,species_a=a.species,species_b=b.species,development_clutches_a=a.clutches_for_development,development_clutches_b=b.clutches_for_development,phy_distance=distance(a.species,b.species),same_waterbody_verified=False,availability_verified=False,eligible=False))
pd.DataFrame(pairs).to_csv(O/'vietnam_locality_pairs.csv',index=False)
