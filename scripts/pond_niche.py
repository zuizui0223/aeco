"""Fixed-pool study-level egg/available microhabitat audit; no imputation."""
from pathlib import Path
from itertools import combinations
import hashlib, json, re
import numpy as np
import pandas as pd

DATA=Path('data/literature/pond_niche')
OUT=Path('results/pond_niche')
POOL=Path('inputs/species_axes.csv')
TREE=Path('inputs/consensus.tre')
POOL_SHA='b7cf4431fea362ab1c07f25bc4d94ae4f27ce3422d2283d6c45d5c4024cef136'
TREE_SHA='5468a97e294f1ea8693bf9abbd85c5b81485de91bd95b835a1da42d5ec16bdf2'

def paths_newick(text):
    # This pinned tree has simple unquoted tip labels and nonnegative lengths.
    toks=re.findall(r'[^\s(),:;]+|[(),:;]',text)
    i=0; parents={}; lengths={}; tips={}
    def parse(parent):
        nonlocal i
        node=len(parents); parents[node]=parent
        if toks[i]=='(':
            i+=1
            while True:
                parse(node)
                if toks[i]==')':
                    i+=1; break
                assert toks[i]==','; i+=1
            if toks[i] not in (':',',',')',';'): i+=1
        else:
            label=toks[i].replace('_',' '); i+=1
            assert label not in tips
            tips[label]=node
        lengths[node]=0.
        if toks[i]==':':
            i+=1; lengths[node]=float(toks[i]); i+=1
        return node
    parse(None); assert toks[i]==';'
    return parents,lengths,tips
def distance(a,b,tree):
    parents,lengths,tips=tree
    if a not in tips or b not in tips: return None
    u=tips[a]; anc={u:0.}; d=0.
    while parents[u] is not None:
        d+=lengths[u]; u=parents[u]; anc[u]=d
    u=tips[b]; d=0.
    while u not in anc:
        d+=lengths[u]; u=parents[u]
    return d+anc[u]

def selection_tv(a,b,avail):
    # smoothed use:availability ratios then normalize across offered categories.
    def w(x):
        v=(x+.5)/avail
        return v/v.sum()
    return float(np.abs(w(a)-w(b)).sum()/2)

def conditional_test(a,b,avail,seed=20261228,draws=9999):
    a,b,avail=map(np.asarray,(a,b,avail))
    assert (avail>0).all() and (a>=0).all() and (b>=0).all()
    assert a.sum()>0 and b.sum()>0 and len(a)>=2
    obs=selection_tv(a,b,avail)
    rng=np.random.default_rng(seed)
    total=a+b
    sims=rng.multivariate_hypergeometric(total,int(a.sum()),size=draws)
    null=np.array([selection_tv(x,total-x,avail) for x in sims])
    return dict(selection_tv=obs,null_mean=float(null.mean()),
                null_sd=float(null.std()),p=(float((1+(null>=obs-1e-12).sum())/(1+draws)) if np.ptp(null)>1e-12 else None))

def self_test():
    assert selection_tv(np.array([5,5]),np.array([5,5]),np.array([5,5]))==0
    r=conditional_test([20,0],[0,20],[10,10],draws=999)
    assert r['p']<=.01
    t=paths_newick('((A:1,B:2):3,C:4);')
    assert distance('A','B',t)==3 and distance('A','C',t)==8
def main():
    self_test()
    for f,h in [(POOL,POOL_SHA),(TREE,TREE_SHA)]:
        assert hashlib.sha256(f.read_bytes()).hexdigest()==h, f'Frozen input changed: {f}'
    pool=pd.read_csv(POOL); assert len(pool)==pool.species.nunique()==408
    portfolios=pool.set_index('species').portfolio.to_dict()
    tree=paths_newick(TREE.read_text())
    OUT.mkdir(parents=True,exist_ok=True)
    def read(name): return pd.read_csv(DATA/(name+'.tsv'),sep='\t',keep_default_na=False)
    s=read('screen'); assert s.study_id.is_unique
    s['fixed_focal_species']=s.focal_species.map(lambda x:';'.join(y for y in x.split(';') if y in portfolios))
    s['fixed_focal_n']=s.fixed_focal_species.map(lambda x:len(x.split(';')) if x else 0)
    s.to_csv(OUT/'screened_studies.csv',index=False)
    local=read('local'); assert set(local.study_id)<=set(s.study_id)
    rows=[]
    for key,g in local.groupby(['study_id','site_id','window','axis']):
        for a,b in combinations(g.itertuples(index=False),2):
            assert a.species in portfolios and b.species in portfolios
            if portfolios[a.species]!=portfolios[b.species]: continue
            d=distance(a.species,b.species,tree)
            label=('indeterminate' if 'broad_not_exhaustive' in (a.interpretation,b.interpretation) else
                   'same_reported_category' if a.observation==b.observation else 'different_reported_category')
            rows.append(dict(zip(['study_id','site_id','window','axis'],key),species_a=a.species,species_b=b.species,portfolio=portfolios[a.species],phy_distance=d,observed_a=a.observation,observed_b=b.observation,contrast=label,availability_verified=False))
    local_pairs=pd.DataFrame(rows)
    local_pairs.to_csv(OUT/'qualitative_pairs.csv',index=False)
    external=read('external'); external['in_fixed_pool']=external.species.isin(portfolios)
    external['used_minus_available_pp']=external.used_pct-external.available_pct
    external['eligible_primary']=False
    external.to_csv(OUT/'external_selection_descriptive.csv',index=False)
    c=read('counts'); valid=[]; exclusions=[]
    # Only independently sampled common offerings at the SAME site/window,
    # not species-specific random points, pooled waters or presence-only data.
    for key,g in c.groupby(['study_id','site_id','window','axis']):
        assert key[0] in set(s.study_id)
        for a,b in combinations(sorted(g.species.unique()),2):
            reason=None
            aa=g[g.species==a].set_index('category'); bb=g[g.species==b].set_index('category')
            if a not in portfolios or b not in portfolios: reason='outside_fixed_pool'
            elif portfolios[a]!=portfolios[b]: reason='different_portfolio'
            elif distance(a,b,tree) is None: reason='missing_phylogeny'
            elif not aa.index.is_unique or not bb.index.is_unique or set(aa.index)!=set(bb.index) or len(aa)<2: reason='incompatible_categories'
            elif not (aa.shared_sampling_verified.eq('yes').all() and bb.shared_sampling_verified.eq('yes').all() and aa.locator.ne('').all() and bb.locator.ne('').all()): reason='unverified_common_sampling'
            else:
                bb=bb.reindex(aa.index)
                arr=np.array([aa.used_n,bb.used_n,aa.available_n,bb.available_n],dtype=float)
                if not np.isfinite(arr).all() or not np.equal(arr,np.floor(arr)).all() or np.any(arr<0): reason='invalid_counts'
                else:
                    u,v,A,B=arr.astype(int)
                    if not np.array_equal(A,B) or np.any(A<=0) or u.sum()==0 or v.sum()==0: reason='different_or_missing_offerings'
            base=dict(zip(['study_id','site_id','window','axis'],key),species_a=a,species_b=b)
            if reason: exclusions.append(dict(base,reason=reason)); continue
            valid.append(dict(base,phy_distance=distance(a,b,tree),portfolio=portfolios[a],n_a=int(u.sum()),n_b=int(v.sum()),**conditional_test(u,v,A)))
    paircols=['study_id','site_id','window','axis','species_a','species_b']
    pd.DataFrame(valid,columns=paircols+['phy_distance','portfolio','n_a','n_b','selection_tv','null_mean','null_sd','p']).to_csv(OUT/'conditional_local_tests.csv',index=False)
    pd.DataFrame(exclusions,columns=paircols+['reason']).to_csv(OUT/'count_exclusions.csv',index=False)
    unique=local_pairs.drop_duplicates(['study_id','species_a','species_b','axis'])
    summary=dict(frozen_pool_n=len(pool),frozen_pool_sha256=POOL_SHA,tree_sha256=TREE_SHA,screened_records=len(s),screen_status_counts=s.screening_status.value_counts().to_dict(),qualitative_studies=int(local_pairs.study_id.nunique()),qualitative_site_pair_incidences=len(local_pairs),qualitative_unique_study_pairs=len(unique),qualitative_unique_pair_labels=unique.contrast.value_counts().to_dict(),qualitative_species_n=len(set(local_pairs.species_a)|set(local_pairs.species_b)),qualitative_pairs_with_phy_distance=int(unique.phy_distance.notna().sum()),primary_count_rows=len(c),eligible_conditional_pair_tests=len(valid),primary_inference='NOT_ESTIMABLE_NO_MATCHED_AVAILABILITY' if not valid else 'LOCAL_TESTS_ONLY_NO_GLOBAL_PHYLOGENETIC_MODEL',global_phylogenetic_effect=None,global_p=None)
    (OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))
if __name__=='__main__': main()
