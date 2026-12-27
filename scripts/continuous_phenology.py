"""Exploratory continuous temporal overlap test on frozen expanded country sources."""
from pathlib import Path
import numpy as np,pandas as pd
N=4999
inp=Path('results/phenology_expansion')
out=Path('results/phenology_continuous');out.mkdir(exist_ok=True,parents=True)
rng=np.random.default_rng(20261227)
stats=[];audit=[];detail=[]
for name in ['forti_literature_month','anuraset_event']:
 d=pd.read_csv(inp/f'{name}_annotated.csv').dropna(subset=['phy_distance']).copy()
 inter=d.shared_months if name.startswith('forti') else d.same_event_n
 denom=d.calls_a+d.calls_b-inter
 assert (denom>0).all() and (inter<=np.minimum(d.calls_a,d.calls_b)).all()
 d['overlap']=inter/denom
 # Match phylogenetic distance and reproductive/calling opportunity.
 d['phy_bin']=np.digitize(d.phy_distance,[25,50,100,200,400])
 low=np.minimum(d.calls_a,d.calls_b);high=np.maximum(d.calls_a,d.calls_b)
 bins=[4,7,10] if name.startswith('forti') else [2,5,20]
 d['low']=np.digitize(low,bins);d['high']=np.digitize(high,bins)
 for adjusted in [True,False]:
    groups=['block','site','phy_bin']+(['low','high'] if adjusted else [])
    by={}; total=0; mobile=0
    for key,z in d.groupby(groups,sort=True):
        total+=1
        y=z.dissimilarity.to_numpy();x=z.overlap.to_numpy()
        if len(z)<2 or np.ptp(y)<1e-12 or np.ptp(x)<1e-12:continue
        mobile+=1
        # Standardized within-stratum covariance; positive means greater overlap
        # with larger structural divergence. Conditional permutation retains all
        # overlap scores and all observed candidate species pairs in each stratum.
        y=(y-y.mean())/y.std();x=(x-x.mean())/x.std()
        obs=np.mean(x*y)
        perm=np.argsort(rng.random((N,len(z))),axis=1)
        null=(x[perm]*y).mean(axis=1)
        k=tuple(key[:2]);n=len(z)
        if k not in by:by[k]=[0,0.,np.zeros(N)]
        by[k][0]+=n;by[k][1]+=n*obs;by[k][2]+=n*null
    keys=sorted(by);blocks=np.array([k[0] for k in keys]);audit.append([name,adjusted,len(d),total,mobile,len(keys),len(set(blocks))])
    if not keys:continue
    o=np.array([by[k][1]/by[k][0] for k in keys]);a=np.array([by[k][2]/by[k][0] for k in keys]);w=np.array([1/sum(blocks==b) for b in blocks]);w/=w.sum()
    cv=d.groupby(['block','site']).rain_cv.mean()
    rain=np.array([cv.loc[k] for k in keys])
    for i,k in enumerate(keys):detail.append([name,adjusted,*k,by[k][0],o[i],a[i].mean(),rain[i]])
    def score(metric,obs,nu,sites,blocks):
        mu=nu.mean(); sd=nu.std()
        stats.append([name,adjusted,metric,sites,blocks,obs,mu,obs-mu,sd,*np.quantile(nu,[.025,.975]),(1+sum(nu>=obs-1e-12))/(N+1) if sd>1e-12 else np.nan])
    score('overlap_divergence',w@o,w@a,len(keys),len(set(blocks)))
    v=np.isfinite(rain)
    if v.sum()>=3 and len(np.unique(rain[v]))>=3:
        b=blocks[v];x=rain[v];wt=np.array([1/sum(b==u) for u in b]);wt/=wt.sum()
        for within in [False,True]:
            z=x.copy()
            if within:
                for u in np.unique(b):z[b==u]-=np.average(x[b==u],weights=wt[b==u])
            else:z-=np.average(x,weights=wt)
            den=wt@(z*z)
            if den>1e-12:score('rain_interaction_within' if within else 'rain_interaction',(wt*z)@o[v]/den,(wt*z)@a[v]/den,int(v.sum()),len(set(b)))
pd.DataFrame(audit,columns=['dataset','breadth_or_effort_control','edges','strata','mobile_strata','sites','blocks']).to_csv(out/'audit.csv',index=False)
pd.DataFrame(detail,columns=['dataset','breadth_or_effort_control','block','site','n_edges','observed','null_mean','rain_cv']).to_csv(out/'sites.csv',index=False)
pd.DataFrame(stats,columns=['dataset','breadth_or_effort_control','metric','sites','blocks','observed','null_mean','excess','null_sd','q025','q975','p_upper']).to_csv(out/'tests.csv',index=False)
print(pd.read_csv(out/'audit.csv').to_string(index=False));print(pd.read_csv(out/'tests.csv').to_string(index=False))
