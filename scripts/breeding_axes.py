"""Fixed-pool, mode-derived breeding axes; exploratory conditional edge null."""
from pathlib import Path
from itertools import combinations
from collections import Counter
from math import comb
import hashlib
import numpy as np
import pandas as pd
N=4999
OUT=Path('results/breeding_axes');OUT.mkdir(parents=True,exist_ok=True)
rng=np.random.default_rng(20261228)
# Source: Nunes-de-Almeida et al. (2021) S2 pp IV-IX, 74 mode descriptions.
# Substrate does not encode foam/nest construction; larval medium is a separate clause.
EGG={
'open_water_surface':[1,13,44,45,65], 'submerged_bed':[2,15,16],
'submerged_vegetation':[3], 'water_container':[4,5,6,7,25,26,46,56],
'depression':[8,9,11,12,47,48,49,50], 'burrow':[10,38,39,40,41,42,43,57,62,63,64],
'subaquatic_chamber':[14,18], 'rock':[17,35], 'root':[19],
'leaf':[20,21,22,23,36,37,51,52,53,61], 'bamboo':[24],
'ground':[27,28,29,30,31,32,33,34,58,59], 'branch':[54,55],
'insect_mound':[60], 'parent':[66,67,68,69,70,71], 'no_external_eggs':[72,73,74]}
LARVA={
'lentic':[1,2,3,4,5,7,8,9,12,23,25,26,33,37,40,45,46,47,49,50,52,53,55,56,57,59,60,61,62,64,65,67,68,70],
'lotic':[6,10,11,13,14,16,17,18,19,22,29,32,36,39,42,44,48,51,54,63,66],
'terrestrial_larva':[21,28,31,41,43,58], 'direct':[20,24,27,35,38,69,71,73,74],
'parent':[15,30,34], 'internal':[72]}
def lookup(d):
    m={v:k for k,vs in d.items() for v in vs}
    assert len(m)==sum(map(len,d.values()))==74 and set(m)==set(range(1,75))
    return m
e,l=lookup(EGG),lookup(LARVA)
p=pd.read_csv('inputs/species_rainfall.csv').query('built_n>0')
p=p[~p.species.isin(pd.read_csv('results/fixed_pool/excluded.csv').species)]
assert len(p)==408 and p.species.is_unique
a=pd.read_csv('architecture/species_portfolios.csv')
p=p.merge(a[['species','modes','portfolio']],on='species',validate='one_to_one',suffixes=('','_source'))
assert len(p)==408 and (p.portfolio==p.portfolio_source).all()
def modes(x):return {int(t) for t in str(x).split(';')}
def encode(x,m):return ';'.join(sorted({m[k] for k in modes(x)}))
def material(x):return ';'.join(sorted({'foam' if k.startswith('foam_') else 'bubble' if k.startswith('bubble_') else 'nonfroth_constructed' if k.startswith('nonfroth_') else 'no_documented_structure' for k in x.split(';')}))
p['egg']=p.modes.map(lambda x:encode(x,e));p['larva']=p.modes.map(lambda x:encode(x,l));p['material']=p.portfolio.map(material)
p[['species','modes','portfolio','material','egg','larva']].to_csv(OUT/'species_axes.csv',index=False)
pd.DataFrame([{'mode':k,'egg':e[k],'larva':l[k]} for k in sorted(e)]).to_csv(OUT/'mode_crosswalk.csv',index=False)
P=p.set_index('species'); tests=[]; audit=[]; site_rows=[]; coverage=[]
def jac(a,b):
    a=set(a.split(';'));b=set(b.split(';'));return 1-len(a&b)/len(a|b)
def degree_draws(q):
    z=q.positive.to_numpy(bool);n=len(q);k=z.sum()
    if comb(n,k)>50000:return None
    pairs=list(zip(q.species_a,q.species_b))
    target=Counter(s for i in np.flatnonzero(z) for s in pairs[i])
    states=[sel for sel in combinations(range(n),k) if Counter(s for i in sel for s in pairs[i])==target]
    assert len(states)>=1
    return np.array(states)[rng.integers(len(states),size=N)] if len(states)>1 else None
def run(d,name,subset,axis,eff,degree):
    cols=['block','site','phy_bin','relation']+(['eff_low','eff_high'] if eff else [])
    by={};nstr=0;mobile=0;vary=0;eligible=0
    for _,q in d.groupby(cols,sort=True):
        n=len(q);z=q.positive.to_numpy(bool);k=z.sum();nstr+=1
        if k==0 or k==n:continue
        eligible+=1
        y=q[axis].to_numpy(float)
        if np.ptp(y)<1e-12:continue
        vary+=1
        if degree:
            sel=degree_draws(q)
            if sel is None:continue
        else:sel=np.argpartition(rng.random((N,n)),k-1,axis=1)[:,:k]
        mobile+=1
        ob=y[z].mean()-y[~z].mean(); ss=y[sel].sum(axis=1); nu=ss/k-(y.sum()-ss)/(n-k)
        key=(q.block.iloc[0],q.site.iloc[0])
        if key not in by:by[key]=[0,0.,np.zeros(N),q.rain_cv.mean()]
        by[key][0]+=n;by[key][1]+=n*ob;by[key][2]+=n*nu
    keys=sorted(by);b=np.array([x[0] for x in keys]);audit.append([name,subset,axis,eff,degree,len(d),nstr,eligible,vary,mobile,len(keys),len(set(b))])
    if not keys:return
    o=np.array([by[k][1]/by[k][0] for k in keys]);a=np.array([by[k][2]/by[k][0] for k in keys]);rain=np.array([by[k][3] for k in keys])
    for i,k in enumerate(keys):site_rows.append([name,subset,axis,eff,degree,*k,by[k][0],o[i],a[i].mean(),rain[i]])
    def score(metric,obs,nu,nsite,nblock):
        mean=nu.mean();sd=nu.std()
        tests.append([name,subset,axis,eff,degree,metric,nsite,nblock,obs,mean,obs-mean,sd,*np.quantile(nu,[.025,.975]),(1+sum(nu>=obs-1e-12))/(N+1) if sd>1e-12 else np.nan,(1+sum(abs(nu-mean)>=abs(obs-mean)-1e-12))/(N+1) if sd>1e-12 else np.nan])
    w=np.array([1/sum(b==t) for t in b]);w/=w.sum()
    score('synchronous_minus_asynchronous',w@o,w@a,len(b),len(set(b)))
    if len(set(b))>=3:
        lob=[np.average(o[b!=t],weights=w[b!=t]) for t in set(b)]
        score('leave_block_min',min(lob),np.min([np.average(a[b!=t],axis=0,weights=w[b!=t]) for t in set(b)],axis=0),len(b),len(set(b)))
    v=np.isfinite(rain)
    if v.sum()>=3 and len(set(rain[v]))>=3:
        bb=b[v];ww=np.array([1/sum(bb==t) for t in bb]);ww/=ww.sum()
        x=rain[v].copy()
        for t in set(bb):x[bb==t]-=np.average(x[bb==t],weights=ww[bb==t])
        den=ww@(x*x)
        if den>1e-12:score('rain_interaction_within_block',(ww*x)@o[v]/den,(ww*x)@a[v]/den,int(v.sum()),len(set(bb)))
for root,names in [('phenology_null',['frog_month','frog_event','voucher_local']),('phenology_expansion',['forti_literature_month','forti_observation_month','anuraset_event'])]:
    for name in names:
        d=pd.read_csv(f'results/{root}/{name}_annotated.csv').dropna(subset=['phy_distance']).copy()
        assert set(d.species_a)|set(d.species_b)<=set(P.index)
        assert not d.duplicated(['block','site','species_a','species_b']).any()
        for axis in ['portfolio','material','egg','larva']:
            d[axis]=[jac(P.loc[a,axis],P.loc[b,axis]) for a,b in zip(d.species_a,d.species_b)]
        assert np.allclose(d.portfolio,d.dissimilarity)
        d['phy_bin']=np.digitize(d.phy_distance,[25,50,100,200,400])
        d['relation']=np.where(d.species_a.map(P.genus)==d.species_b.map(P.genus),'genus',np.where(d.species_a.map(P.family_as_used)==d.species_b.map(P.family_as_used),'family','different'))
        bins=[4,7,10] if name.startswith('forti_literature') else [2,5,20]
        if 'calls_a' not in d:d['calls_a']=0;d['calls_b']=0
        d['eff_low']=np.digitize(np.minimum(d.calls_a,d.calls_b),bins);d['eff_high']=np.digitize(np.maximum(d.calls_a,d.calls_b),bins)
        for subset,q in [('all',d),('same_material',d[d.material==0]),('same_structure',d[d.portfolio==0])]:
            coverage.append([name,subset,len(q),q.positive.sum(),q.site.nunique(),q[['species_a','species_b']].drop_duplicates().shape[0],(q.egg>0).sum(),(q.larva>0).sum()])
            q.to_csv(OUT/f'{name}_{subset}.csv',index=False)
            for axis in (['portfolio','material','egg','larva'] if subset=='all' else (['portfolio','egg','larva'] if subset=='same_material' else ['egg','larva'])):
                for eff,degree in [(False,False),(True,False),(True,True)]:
                    if name=='voucher_local' and eff:continue
                    run(q,name,subset,axis,eff,degree)
pd.DataFrame(coverage,columns=['dataset','subset','edges','synchronous','sites','unique_pairs','egg_different','larva_different']).to_csv(OUT/'coverage.csv',index=False)
pd.DataFrame(audit,columns=['dataset','subset','axis','effort','degree','edges','strata','mixed_labels','varying_trait','mobile','sites','blocks']).to_csv(OUT/'audit.csv',index=False)
pd.DataFrame(site_rows,columns=['dataset','subset','axis','effort','degree','block','site','edges','observed','null_mean','rain_cv']).to_csv(OUT/'sites.csv',index=False)
pd.DataFrame(tests,columns=['dataset','subset','axis','effort','degree','metric','sites','blocks','observed','null_mean','excess','null_sd','q025','q975','p_upper','p_two']).to_csv(OUT/'tests.csv',index=False)
print(pd.read_csv(OUT/'coverage.csv').to_string(index=False))
print(pd.read_csv(OUT/'tests.csv').query("effort and not degree and metric=='synchronous_minus_asynchronous'").to_string(index=False))
