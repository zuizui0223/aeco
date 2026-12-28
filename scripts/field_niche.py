"""Literature-coded breeding setting, fixed 408-species pool. No mode-derived habitat values."""
import itertools
from pathlib import Path
import pandas as pd
import numpy as np
N=4999
rng=np.random.default_rng(20261228)
out=Path('results/field_niche');out.mkdir(parents=True,exist_ok=True)
p=pd.read_csv('inputs/species_axes.csv').set_index('species')
assert len(p)==408 and p.index.is_unique
e=pd.read_csv('data/literature/field_niche_evidence.tsv',sep='\t',keep_default_na=False)
assert set(e.species)<=set(p.index) and set(e.tier)=={'primary','account'}
# A seasonally flooded nest is not proof that the receiving waterbody is temporary.
e['flood_context']=e.hydroperiod.map(lambda x:'seasonal_inundation' if x=='seasonal' else '')
e['hydroperiod']=e.hydroperiod.replace({'seasonal':'','not_aquatic':''})
# Nest in a basin vs bank; 'centre' means basin interior, not precise geometric centre.
axes=['hydroperiod','flow','position','cover','waterbody']
def union(x):return frozenset(k for v in x for k in v.split(';') if k)
def distance(a,b):return 1-len(a&b)/len(a|b)
def score(stat,obs,sim,n,blocks,mobile):
    sd=float(np.std(sim)) if len(sim) else np.nan
    return [stat,n,blocks,mobile,obs,float(np.mean(sim)) if len(sim) else np.nan,sd,
            (1+(sim>=obs-1e-12).sum())/(N+1) if sd>1e-12 else np.nan]
coverage=[];results=[];site_audit=[];pair_rows=[];pool_rows=[]
for tier in ['primary','all']:
    ev=e if tier=='all' else e[e.tier=='primary']
    traits={ax:ev.groupby('species')[ax].agg(union).to_dict() for ax in axes}
    for sp in p.index:
        pool_rows.append([tier,sp,*[';'.join(sorted(traits[ax].get(sp,set()))) for ax in axes]])
    for name in ['frog_month','frog_event','forti_literature_month','forti_observation_month','anuraset_event']:
        d=pd.read_csv(f'inputs/breeding_axes/{name}_same_structure.csv')
        assert set(d.species_a)|set(d.species_b)<=set(p.index)
        assert all(p.loc[a,'portfolio']==p.loc[b,'portfolio'] for a,b in zip(d.species_a,d.species_b))
        for ax in axes:
            t={s:v for s,v in traits[ax].items() if v}
            q=d[d.species_a.isin(t)&d.species_b.isin(t)].copy()
            q['dist']=[distance(t[a],t[b]) for a,b in zip(q.species_a,q.species_b)]
            pairs=q.groupby(['species_a','species_b'],as_index=False).agg(incidences=('positive','size'),positive=('positive','sum'),dist=('dist','first'))
            coverage.append([tier,name,ax,len(d),len(q),int(q.positive.sum()),len(pairs),int((pairs.positive>0).sum()),q.site.nunique(),q.block.nunique(),len(set(q.species_a)|set(q.species_b))])
            for row in pairs.itertuples():pair_rows.append([tier,name,ax,row.species_a,row.species_b,row.incidences,row.positive,row.dist])
            if len(q)==0:continue
            # Whole-species phenotype permutations: fixed species, observed graph, phy distances,
            # repeated pairs and availability; shuffle only within exact architecture and genus.
            spp=sorted(set(q.species_a)|set(q.species_b));idx={s:i for i,s in enumerate(spp)}
            mat=np.array([[distance(t[a],t[b]) for b in spp] for a in spp])
            groups={}
            for s in spp:groups.setdefault((s.split()[0],p.loc[s,'portfolio']),[]).append(idx[s])
            perm=np.tile(np.arange(len(spp)),(N,1))
            mobile=0
            for ids in groups.values():
                if len(ids)>1 and len({t[spp[i]] for i in ids})>1:
                    perm[:,ids]=np.array(ids)[np.argsort(rng.random((N,len(ids))),axis=1)]
                    mobile+=1
            ii=pairs.species_a.map(idx).to_numpy();jj=pairs.species_b.map(idx).to_numpy()
            sim=mat[perm[:,ii],perm[:,jj]]
            # Primary statistic equal unique-pair weighting; no pseudoreplication from repeated sites.
            for stat,mask in [('synchronous_pair_mean',pairs.positive>0)]:
                if mask.any():
                    r=score(stat,pairs.dist[mask].mean(),sim[:,mask].mean(1),int(mask.sum()),q.block.nunique(),mobile)
                    results.append([tier,name,ax,*r])
            # Association with synchrony conditional on the exact local community and distance/effort strata.
            # Reuse the same global species phenotype permutation at every site.
            by={};used=0
            for key,z in q.groupby(['block','site','phy_bin','relation','eff_low','eff_high']):
                pos=z.positive.to_numpy(bool)
                if pos.all() or not pos.any():continue
                a=z.species_a.map(idx).to_numpy();b=z.species_b.map(idx).to_numpy()
                obs=z.dist[pos].mean()-z.dist[~pos].mean()
                s=mat[perm[:,a],perm[:,b]];null=s[:,pos].mean(1)-s[:,~pos].mean(1)
                key=key[:2];used+=1
                if key not in by:by[key]=[0,0.,np.zeros(N)]
                by[key][0]+=len(z);by[key][1]+=len(z)*obs;by[key][2]+=len(z)*null
            site_audit.append([tier,name,ax,used,len(by),len({x[0] for x in by}),mobile])
            if by:
                keys=sorted(by);blocks=np.array([k[0] for k in keys]);w=np.array([1/sum(blocks==b) for b in blocks]);w/=w.sum()
                obs=w@np.array([by[k][1]/by[k][0] for k in keys]);null=w@np.array([by[k][2]/by[k][0] for k in keys])
                results.append([tier,name,ax,*score('matched_synchrony_contrast',obs,null,len(keys),len(set(blocks)),mobile)])
pd.DataFrame(pool_rows,columns=['tier','species',*axes]).to_csv(out/'fixed_pool_coverage.csv',index=False)
pd.DataFrame(coverage,columns=['tier','dataset','axis','candidate_edges','known_edges','positive_edges','unique_pairs','positive_pairs','sites','blocks','species']).to_csv(out/'coverage.csv',index=False)
pd.DataFrame(pair_rows,columns=['tier','dataset','axis','species_a','species_b','incidences','positive','dissimilarity']).to_csv(out/'pairs.csv',index=False)
pd.DataFrame(site_audit,columns=['tier','dataset','axis','matched_strata','matched_sites','matched_blocks','mobile_genus_architecture_groups']).to_csv(out/'matched_audit.csv',index=False)
r=pd.DataFrame(results,columns=['tier','dataset','axis','statistic','n','blocks','mobile_groups','observed','null_mean','null_sd','p_upper'])
r['excess']=r.observed-r.null_mean
r.to_csv(out/'tests.csv',index=False)
print(pd.read_csv(out/'coverage.csv').to_string(index=False))
print(r[r.null_sd>1e-12].to_string(index=False))
