"""Compare descriptive documented oviposition niche profiles within frozen architectures.
No trait imputation, no pseudo-absence, no causal environmental selection estimates.
"""
from pathlib import Path
import hashlib,json,re
from itertools import combinations
import numpy as np
import pandas as pd
D=Path('inputs/axes'); O=Path('results/microdiversity');O.mkdir(parents=True,exist_ok=True)
def pin(path,sha):
 assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==sha,path
pin(D/'species_axes.csv','b7cf4431fea362ab1c07f25bc4d94ae4f27ce3422d2283d6c45d5c4024cef136')
pin('inputs/displacement/consensus.tre','5468a97e294f1ea8693bf9abbd85c5b81485de91bd95b835a1da42d5ec16bdf2')
pin('inputs/rain/species_rainfall.csv','992512548d0224d941907bdb3a8620a1c1b4fc1935ffeb6b3837e7c9fca88b39')
p=pd.read_csv(D/'species_axes.csv');assert len(p)==p.species.nunique()==408
p=p.merge(pd.read_csv('inputs/rain/species_rainfall.csv')[['species','family_as_used','genus','dominant_region','annual_mm','seasonality_cv','rain_supported']],on='species',validate='one_to_one',how='left')
assert len(p)==408
e=pd.read_csv('macro/micro/records.tsv',sep='\t');assert set(e.species)<=set(p.species)
assert not e.duplicated(['study','species','axis']).any()
assert e.source.str.startswith('https://').all()
assert set(e.tier)=={'primary','secondary'}
# Unit and observation-type separation; no nest thickness or perch height.
num=e.axis!='substrate';assert (e.loc[num,['estimate','lo','hi']].notna().any(axis=1)).all()
assert (e.loc[num,'unit']==e.loc[num,'axis'].map(lambda x:'mL' if x=='water_volume' else 'm2' if x=='water_area' else 'cm')).all()
assert (e.loc[num,['estimate','lo','hi']].min(axis=1)>=0).all()
assert not ((e.lo>e.hi)&e.lo.notna()&e.hi.notna()).any()
p=p.set_index('species')
# Exact pinned branch-length tree; simple Newick traversal.
T=re.findall(r'[^(),:;\s]+|[(),:;]',Path('inputs/displacement/consensus.tre').read_text().strip());pos=0;path={};par=[];length=[]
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
parse(-1);assert T[pos]==';'
def lineage(s):
 n=path[s];z={};d=0.
 while n>=0:z[n]=d;d+=length[n];n=par[n]
 return z
L={s:lineage(s) for s in p.index if s in path}
def distance(a,b):
 x,y=L[a],L[b];return min(x[k]+y[k] for k in x.keys()&y.keys())
# Reference scales fixed from outcome-free full comparison pool.
valid=p[p.rain_supported.eq(True)&p.annual_mm.gt(0)&p.seasonality_cv.notna()&p.index.isin(L)].copy()
Z=np.c_[np.log(valid.annual_mm.values),valid.seasonality_cv.values];Z=(Z-Z.mean(0))/Z.std(0)
clim=dict(zip(valid.index,Z))
ps=[distance(a,b) for _,g in valid.groupby('portfolio') for a,b in combinations(g.index,2)]
phy_scale=float(np.median(ps));assert phy_scale>0
cov=[];profiles=[];rows=[];pred=[];div=[];pair_rows=[];pair_support=[]
axes=sorted(e.axis.unique())
flags={'Leiopelma archeyi':'field tree-fern cavity vs frozen burrow', 'Philoria loveridgei':'reported unfoamed jelly vs frozen foam depression', 'Polypedates insularis':'documented artificial tank/barrel substrates vs frozen leaf/branch', 'Rhacophorus reinwardtii':'reported ground and trunk foam vs frozen leaf/branch', 'Engystomops pustulosus':'documented unusual tree-hole foam vs floating', 'Physalaemus cuvieri':'reported bank soil contact vs frozen floating', 'Chiromantis nongkhorensis':'reported arboreal foam vs frozen floating', 'Polypedates taeniatus':'reported ground foam vs frozen leaf/branch', 'Rhacophorus vampyrus':'reported tree cavity foam vs frozen leaf/branch'}
pd.DataFrame([dict(species=s,portfolio=p.loc[s,'portfolio'],reason=r) for s,r in flags.items()]).to_csv(O/'architecture_conflict_flags.csv',index=False)
for tier in ['primary','all','primary_compatible']:
 for axis in axes:
  g=e[e.axis.eq(axis)&(e.tier.eq('primary') if tier!='all' else True)].copy()
  if tier=='primary_compatible':g=g[~g.species.isin(flags)]
  for name,h in p.groupby('portfolio'):
   q=g[g.species.isin(h.index)]
   cov.append(dict(tier=tier,axis=axis,portfolio=name,pool_n=len(h),records=len(q),observed_species=q.species.nunique()))
  # Discrete profiles are documented use sets, never proportions or true absences.
  if axis=='substrate':
   cats=sorted(set(';'.join(g.substrate.dropna()).split(';')))
   Y={s:np.array([int(k in set(';'.join(h.substrate).split(';'))) for k in cats],float) for s,h in g.groupby('species')}
   for s,v in Y.items():profiles.append(dict(tier=tier,axis=axis,species=s,portfolio=p.loc[s,'portfolio'],value=';'.join(np.array(cats)[v>0])))
   Y={s:y/y.sum() for s,y in Y.items()}
   modes={'documented_set':Y}
  else:
   # Exact point/mean and range midpoint are separate estimands; no imputation for one-sided intervals.
   modes={}
   for method in ['reported_point','range_midpoint_sensitivity']:
    g['v']=g.estimate
    if method=='range_midpoint_sensitivity':g['v']=g.estimate.fillna((g.lo+g.hi)/2)
    # Within species mean of source-specific log values, not weighted by clutches.
    hu=g.dropna(subset=['v']).copy();hu['logv']=np.log1p(hu.v)
    # Collapse multiple observations from the same publication before pooling sources.
    # Equal source weight, not pseudo-replicating many strata of a single study.
    source_mean=hu.groupby(['species','source']).logv.mean().groupby('species').mean()
    Y={s:np.array([v]) for s,v in source_mean.items()}
    modes[method]=Y
    for s,v in Y.items():profiles.append(dict(tier=tier,axis=axis,species=s,portfolio=p.loc[s,'portfolio'],value=float(v[0]),method=method))
  for method,Y in modes.items():
   for port,h in p.groupby('portfolio'):
    ss=sorted(set(Y)&set(h.index));ds=[]
    for a,b in combinations(ss,2):
     if axis=='substrate':
      x,y=Y[a]>0,Y[b]>0;d=1-(x&y).sum()/(x|y).sum()
     else:d=abs(Y[a][0]-Y[b][0])
     ds.append(d)
    div.append(dict(tier=tier,axis=axis,method=method,portfolio=port,species=len(ss),pairs=len(ds),mean_distance=np.mean(ds) if ds else np.nan))
   # Predict every held-out profile from species of identical architecture.
   # At least three training species, and all methods evaluated on identical test rows.
   test=sorted(set(Y)&set(valid.index)); base=dict(tier=tier,axis=axis,method=method)
   field_regions=g.groupby('species').region.agg(set).to_dict()
   sources=g.groupby('species').source.agg(set).to_dict()
   # Direct differentiation test: two held-out species in the same observed region
   # and exact architecture, with common training outside the entire test region.
   # Multi-region species are not used as test pairs because profiles aggregate locations.
   # L2 on the same profiles as the individual model; baseline is training pair mean distance.
   pair_start=len(pair_rows)
   for reg in sorted(set.union(*(field_regions[t] for t in test)) if test else set()):
    for port in sorted(set(valid.loc[test,'portfolio'])):
     target=[t for t in test if valid.loc[t,'portfolio']==port and field_regions[t]=={reg}]
     train=[t for t in test if valid.loc[t,'portfolio']==port and reg not in field_regions[t]]
     if len(target)<2 or len(train)<3:continue
     Yt=np.vstack([Y[t] for t in train])
     baseline=float(np.mean([np.linalg.norm(Y[a]-Y[b]) for a,b in combinations(train,2)]))
     models={m:{} for m in ['phylogeny','climate','joint']}
     for t in target:
      wp=np.exp(-np.array([distance(t,a) for a in train])/phy_scale)
      wc=np.exp(-np.array([np.linalg.norm(clim[t]-clim[a]) for a in train])**2/2)
      for m,w in [('phylogeny',wp),('climate',wc),('joint',wp*wc)]:
       models[m][t]=np.average(Yt,axis=0,weights=w)
     for a,b in combinations(target,2):
      obs=float(np.linalg.norm(Y[a]-Y[b]))
      rec=dict(**base,field_region=reg,architecture=port,species_a=a,species_b=b,n_train=len(train),observed=obs,baseline=baseline)
      for m in models:rec[m]=float(np.linalg.norm(models[m][a]-models[m][b]))
      pair_rows.append(rec)
   ps=pair_rows[pair_start:]
   pair_support.append(dict(**base,n_pairs=len(ps),n_regions=len({r['field_region'] for r in ps}),n_species=len({r[k] for r in ps for k in ['species_a','species_b']}),status='DESCRIPTIVE_ONLY' if ps else 'NOT_ESTIMABLE'))
   for split in ['species','genus','region','family','field_region','source']:
    errors={m:[] for m in ['portfolio','phylogeny','climate','joint']};used=[]
    for s in test:
     h=valid.loc[s];train=[t for t in test if t!=s and valid.loc[t,'portfolio']==h.portfolio]
     if split=='field_region':
      train=[t for t in train if not field_regions[t]&field_regions[s]]
     elif split=='source':
      train=[t for t in train if not sources[t]&sources[s]]
     elif split!='species':
      col={'genus':'genus','region':'dominant_region','family':'family_as_used'}[split];train=[t for t in train if valid.loc[t,col]!=h[col]]
     if len(train)<3:continue
     phy=np.array([distance(s,t) for t in train]);cl=np.array([np.linalg.norm(clim[s]-clim[t]) for t in train])
     wp=np.exp(-phy/phy_scale);wc=np.exp(-cl**2/2);Yt=np.vstack([Y[t] for t in train])
     row=dict(**base,split=split,species=s,architecture=h.portfolio,genus=h.genus,region=h.dominant_region,field_region=';'.join(sorted(field_regions[s])),n_train=len(train))
     for m,w in [('portfolio',np.ones(len(train))),('phylogeny',wp),('climate',wc),('joint',wp*wc)]:
      estimate=np.average(Yt,axis=0,weights=w);err=float(np.sum((estimate-Y[s])**2));errors[m].append(err);row[m]=err
     pred.append(row);used.append(s)
    if used:
     B=np.mean(errors['portfolio'])
     for m,errs in errors.items():
      rows.append(dict(**base,split=split,model=m,n_test=len(used),n_genus=valid.loc[used,'genus'].nunique(),n_region=valid.loc[used,'dominant_region'].nunique(),n_field_region=len(set.union(*(field_regions[s] for s in used))),n_portfolio=valid.loc[used,'portfolio'].nunique(),mse=np.mean(errs),skill_vs_portfolio=1-np.mean(errs)/B if B>1e-15 else np.nan,status='EXPLORATORY' if len(used)>=10 else 'LOW_SUPPORT'))
    else:rows.append(dict(**base,split=split,model='none',n_test=0,status='NOT_ESTIMABLE'))
pd.DataFrame(cov).to_csv(O/'coverage_by_portfolio.csv',index=False)
pd.DataFrame(profiles).to_csv(O/'species_profiles.csv',index=False)
pd.DataFrame(div).to_csv(O/'within_portfolio_disparity.csv',index=False)
pd.DataFrame(pred).to_csv(O/'held_out_errors.csv',index=False)
# Per field-region and architecture errors, not a pooled region-weighted estimate.
P=pd.DataFrame(pred)
if not P.empty:
 Rg=P[P.split.eq('field_region')].groupby(['tier','axis','method','field_region','architecture'],as_index=False).agg(n_test=('species','size'),baseline=('portfolio','mean'),phylogeny=('phylogeny','mean'),climate=('climate','mean'),joint=('joint','mean'))
 Rg.to_csv(O/'field_region_architecture_errors.csv',index=False)
 for m in ['phylogeny','climate','joint']:
  Rg[m+'_skill']=1-Rg[m]/Rg.baseline.where(Rg.baseline>1e-15)
 Rg.to_csv(O/'field_region_architecture_errors.csv',index=False)
pd.DataFrame(pair_support).to_csv(O/'field_region_pair_support.csv',index=False)
pd.DataFrame(pair_rows,columns=['tier','axis','method','field_region','architecture','species_a','species_b','n_train','observed','baseline','phylogeny','climate','joint']).to_csv(O/'field_region_pair_predictions.csv',index=False)
# Pair estimates are not independent; report cell-mean errors and region-balanced
# summary descriptively, never a pair-level significance test.
pairdf=pd.DataFrame(pair_rows)
if not pairdf.empty:
 for m in ['baseline','phylogeny','climate','joint']:
  pairdf[m+'_sqerr']=(pairdf[m]-pairdf.observed)**2
 keys=['tier','axis','method','field_region','architecture']
 ag=pairdf.groupby(keys,as_index=False).agg(n_pairs=('observed','size'),**{m:(m+'_sqerr','mean') for m in ['baseline','phylogeny','climate','joint']})
 ag.to_csv(O/'field_region_pair_cell_errors.csv',index=False)
 region=ag.groupby(['tier','axis','method','field_region'],as_index=False)[['baseline','phylogeny','climate','joint']].mean()
 balanced=region.groupby(['tier','axis','method'],as_index=False).agg(n_regions=('field_region','size'),**{m:(m,'mean') for m in ['baseline','phylogeny','climate','joint']})
 for m in ['phylogeny','climate','joint']:
  balanced[m+'_skill']=1-balanced[m]/balanced.baseline.where(balanced.baseline>1e-15)
 balanced.to_csv(O/'field_region_pair_balanced_errors.csv',index=False)
else:
 pd.DataFrame(columns=['tier','axis','method','field_region','architecture','n_pairs','baseline','phylogeny','climate','joint']).to_csv(O/'field_region_pair_cell_errors.csv',index=False)
 pd.DataFrame(columns=['tier','axis','method','n_regions','baseline','phylogeny','climate','joint','phylogeny_skill','climate_skill','joint_skill']).to_csv(O/'field_region_pair_balanced_errors.csv',index=False)
R=pd.DataFrame(rows);R.to_csv(O/'prediction_comparison.csv',index=False)
# Within-study substrate effect for Okinawa table: descriptive weighted mean,
# pooled summaries are not independent species.
o=e[e.study.str.startswith('Okinawa2012_')&e.axis.eq('height')]
summary=dict(pool_n=len(p),records=len(e),species_n=e.species.nunique(),primary_species_n=e[e.tier=='primary'].species.nunique(),primary_records=int((e.tier=='primary').sum()),primary_axes=e[e.tier=='primary'].groupby('axis').species.nunique().to_dict(),primary_regions=sorted(e[e.tier=='primary'].region.unique()),eligible_climate_tree_n=len(valid),phy_scale=phy_scale,okinawa_n=int(o.n.sum()),okinawa_weighted_height_cm=float(np.average(o.estimate,weights=o.n)),inference='Descriptive pilot; observed use only; no availability-adjusted selection or global claim.')
(O/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2));print(R.query("axis=='substrate' or axis=='height'").to_string(index=False))
