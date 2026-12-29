"""Conditional edge-label tests: fixed local candidate graphs, phylogenetic distance strata, optional exact positive degree."""
from pathlib import Path
from itertools import combinations
from math import comb
from collections import Counter
from functools import lru_cache
import json
import numpy as np
import pandas as pd
from Bio import Phylo
from null_utils import OUT
OUT=Path('results/phenology_sensitivity');OUT.mkdir(exist_ok=True,parents=True)
INPUT=Path('results/phenology_null')
N=4999
pool=pd.read_csv('rain.csv').query('built_n>0')
pool=pool[~pool.species.isin(pd.read_csv('results/fixed_pool/excluded.csv').species)]
assert len(pool)==408 and pool.species.is_unique
portfolio={r.species:set(r.portfolio.split(';')) for r in pool.itertuples()}
family=pool.set_index('species').family_as_used.to_dict()
genus=pool.set_index('species').genus.to_dict()
tree=Phylo.read('inputs/consensus.tre','newick')
depth=tree.depths()
parent={c:p for p in tree.find_clades() for c in p.clades}
tips={x.name.replace('_',' '):x for x in tree.get_terminals()}
assert len(tips)==len(tree.get_terminals())
@lru_cache(None)
def distance(a,b):
    if a not in tips or b not in tips:return np.nan
    u,v=tips[a],tips[b]; seen={u}
    while u in parent:u=parent[u];seen.add(u)
    while v not in seen:v=parent[v]
    return depth[tips[a]]+depth[tips[b]]-2*depth[v]
def effort(n):return np.digitize(n,[2,5,20])
def degree_states(q,k,site_joint=False):
    # Exact enumeration of labels within the fixed stratum; no edge or species is replaced.
    # Large strata are frozen rather than approximated by a biased random walk.
    n=len(q); old=q.positive.to_numpy(int); ab=list(zip(q.species_a,q.species_b))
    if comb(n,k)>50000:return None,'cap'
    target=Counter(v for i in np.flatnonzero(old) for v in ab[i])
    strata=list(q['stratum_key']) if site_joint else None
    target_strata=Counter(strata[i] for i in np.flatnonzero(old)) if site_joint else None
    valid=[]
    for sel in combinations(range(n),k):
        if Counter(v for i in sel for v in ab[i])==target and (not site_joint or Counter(strata[i] for i in sel)==target_strata):valid.append(sel)
    assert len(valid)>0
    if len(valid)==1:return None,'fixed_degree'
    return np.array(valid,dtype=int),'mobile'
def test(name,d,bins,method,effort_control,seed):
    d=d.copy()
    d['distance_bin']=np.digitize(d.phy_distance,bins)
    d['relation']=np.where(d.species_a.map(genus)==d.species_b.map(genus),'genus',np.where(d.species_a.map(family)==d.species_b.map(family),'family','different_family'))
    cols=['block','site','distance_bin']
    if effort_control:
        d['calls_low']=effort(np.minimum(d.calls_a,d.calls_b))
        d['calls_high']=effort(np.maximum(d.calls_a,d.calls_b))
        cols+=['calls_low','calls_high']
    if method=='site_degree':
        d['stratum_key']=list(map(tuple,d[cols[2:]].to_numpy()))
        cols=['block','site']
    rng=np.random.default_rng(seed);results=[]; pieces=[]; site_rows=[]; audit=Counter()
    climate=d.groupby(['block','site']).rain_cv.mean()
    for key,q in d.groupby(cols,sort=True,dropna=False):
        n=len(q);k=int(q.positive.sum());audit['strata']+=1
        if not 0<k<n:audit['fixed_label']+=1;continue
        if method=='site_degree':
            states,status=degree_states(q,k,True)
            audit[status]+=1
            if states is None:continue
            select=states[rng.integers(len(states),size=N)]
        else:
            select=np.argpartition(rng.random((N,n)),k-1,axis=1)[:,:k]
            audit['mobile']+=1
        v=q.dissimilarity.to_numpy(float);p=q.phy_distance.to_numpy(float);z=q.positive.to_numpy(bool)
        def contrast(values,sums):return sums/k-(values.sum()-sums)/(n-k)
        obs=contrast(v,v[z].sum())
        null=contrast(v,v[select].sum(axis=1))
        pobs=contrast(p,p[z].sum()); pnull=contrast(p,p[select].sum(axis=1))
        if np.std(null)>1e-12:audit['trait_mobile_strata']+=1
        pieces.append((key[0],key[1],n,k,obs,null,pobs,pnull))
        results.append([name,method,effort_control,key[0],key[1],key[2] if len(key)>2 else 'joint','distance_only',n,k,obs,null.mean(),pobs,pnull.mean(),climate.loc[key[:2]]])
    pd.DataFrame(results,columns=['dataset','method','effort_control','block','site','distance_bin','relation','edges','positive','observed_delta','null_delta','phy_delta','null_phy_delta','rain_cv']).to_csv(OUT/f'{name}_{method}_{effort_control}_strata.csv',index=False)
    if not pieces:return [],dict(dataset=name,method=method,effort_control=effort_control,**audit,informative_sites=0,informative_blocks=0)
    # Across eligible strata within each local site, equal weight per pair; then equal site
    # weights within blocks and equal block weights. Only mobile strata contribute.
    by={}
    for b,s,n,k,ob,nu,po,pn in pieces:
        if (b,s) not in by:by[b,s]=[0,0.,np.zeros(N),0.,np.zeros(N),0]
        row=by[b,s];row[0]+=n;row[1]+=n*ob;row[2]+=n*nu;row[3]+=n*po;row[4]+=n*pn;row[5]+=k
    keys=sorted(by);blocks=np.array([b for b,s in keys]);ob=np.array([by[k][1]/by[k][0] for k in keys])
    nu=np.array([by[k][2]/by[k][0] for k in keys]); pd_ob=np.array([by[k][3]/by[k][0] for k in keys]);pd_nu=np.array([by[k][4]/by[k][0] for k in keys])
    cv=np.array([climate.loc[k] for k in keys]);w=np.array([1/sum(blocks==b) for b in blocks]);w/=w.sum()
    for i,key in enumerate(keys):
        site_rows.append([name,method,effort_control,*key,by[key][0],by[key][5],cv[i],ob[i],nu[i].mean(),pd_ob[i],pd_nu[i].mean()])
    pd.DataFrame(site_rows,columns=['dataset','method','effort_control','block','site','edges','positive','rain_cv','observed_delta','null_delta','phy_delta','null_phy_delta']).to_csv(OUT/f'{name}_{method}_{effort_control}_sites.csv',index=False)
    def score(metric,obs,draws,nsite,nblock):
        if not np.isfinite(obs) or len(draws)!=N:return
        center=float(draws.mean()); sd=float(draws.std())
        # No p-value when the statistic is invariant under the legal null.
        pplus=(1+sum(draws>=obs-1e-12))/(N+1) if sd>1e-12 else np.nan
        ptwo=(1+sum(abs(draws-center)>=abs(obs-center)-1e-12))/(N+1) if sd>1e-12 else np.nan
        stats.append([name,method,effort_control,metric,nsite,nblock,obs,center,obs-center,sd,*np.quantile(draws,[.025,.975]),pplus,ptwo])
    stats=[]
    score('trait_delta',w@ob,w@nu,len(keys),len(set(blocks)))
    score('phy_distance_delta',w@pd_ob,w@pd_nu,len(keys),len(set(blocks)))
    # Rainfall interaction: continuous slope of the within-stratum dissimilarity
    # contrast versus site climate, with/without block demeaning.
    good=np.isfinite(cv)
    if good.sum()>=3 and len(np.unique(cv[good]))>=3:
        b=blocks[good];v=cv[good];x=ob[good];sim=nu[good]
        wt=np.array([1/sum(b==r) for r in b]);wt/=wt.sum()
        for within in (False,True):
            z=v.copy()
            if within:
                for r in np.unique(b):z[b==r]-=np.average(v[b==r],weights=wt[b==r])
            else:z-=np.average(v,weights=wt)
            denom=wt@(z*z)
            if denom>1e-12:score('rain_interaction_within_block' if within else 'rain_interaction',((wt*z)@x)/denom,((wt*z)@sim)/denom,int(good.sum()),len(set(b)))
    return stats,dict(dataset=name,method=method,effort_control=effort_control,**audit,informative_sites=len(keys),informative_blocks=len(set(blocks)),trait_mobile_sites=int((np.std(nu,axis=1)>1e-12).sum()),trait_mobile_blocks=len(set(blocks[np.std(nu,axis=1)>1e-12])),informative_edges=sum(by[k][0] for k in keys),informative_positive=sum(by[k][5] for k in keys),rain_sites=int(good.sum()),rain_values=len(np.unique(cv[good])))
allstats=[];audits=[];coverage=[]
for j,name in enumerate(['voucher_region','voucher_local','frog_month','frog_event']):
    d=pd.read_csv(INPUT/f'{name}_edges.csv')
    assert set(d.species_a)|set(d.species_b)<=set(portfolio)
    assert not d.duplicated(['block','site','species_a','species_b']).any()
    assert d.positive.isin([0,1]).all()
    d['phy_distance']=[distance(a,b) for a,b in zip(d.species_a,d.species_b)]
    d['dissimilarity']=[1-len(portfolio[a]&portfolio[b])/len(portfolio[a]|portfolio[b]) for a,b in zip(d.species_a,d.species_b)]
    coverage.append(dict(dataset=name,edges=len(d),positive=int(d.positive.sum()),sites=d.site.nunique(),blocks=d.block.nunique(),unique_species=len(set(d.species_a)|set(d.species_b)),tree_supported=int(d.phy_distance.notna().sum()),rain_supported=int(d.rain_cv.notna().sum()),unique_pairs=len(d[['species_a','species_b']].drop_duplicates())))
    d.to_csv(OUT/f'{name}_annotated.csv',index=False)
    d=d[d.phy_distance.notna()].copy()
    for i,(variant,method,eff,bins) in enumerate([
        ('distance_only','stratified',name.startswith('frog'),[25,50,100,200,400]),
        ('fine_distance','stratified',name.startswith('frog'),list(range(25,700,25))),
        ('distance_only','site_degree',name.startswith('frog'),[25,50,100,200,400]),
        ('fine_distance','site_degree',name.startswith('frog'),list(range(25,700,25))),
        ('distance_only','stratified',False,[25,50,100,200,400])]):
        if i==4 and not name.startswith('frog'):continue
        stats,audit=test(name+'_'+variant,d,bins,method,eff,58101+j*10+i)
        allstats.extend(stats);audits.append(audit)
columns=['dataset','method','effort_control','metric','sites','blocks','observed','null_mean','excess','null_sd','null_q025','null_q975','p_upper','p_two_sided']
r=pd.DataFrame(allstats,columns=columns);r.to_csv(OUT/'tests.csv',index=False)
pd.DataFrame(audits).to_csv(OUT/'null_audit.csv',index=False)
pd.DataFrame(coverage).to_csv(OUT/'coverage.csv',index=False)
print(pd.DataFrame(coverage).to_string(index=False),flush=True)
print(pd.DataFrame(audits).to_string(index=False),flush=True)
print(r.to_string(index=False),flush=True)
