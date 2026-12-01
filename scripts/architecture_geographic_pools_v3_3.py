#!/usr/bin/env python3
"""V3.3: distinguish geography-specific conditional mean shifts from
generic subdivision into equally sized permutation strata.
Same historical data as V3.1/V3.2; not an independent replication.
"""
from functools import lru_cache
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from builder_redundancy_v3_2 import get_frame, matrix, SCHEMES, LABELS

OUT=Path("results/v3.3")
V32=Path("scratch/v32")
N=499
SEED=20261203
H={
 "builder_grid_200km.csv":"2894d7d0bae4f5ea2d3961f721adf05156507f30c40e41937b3c7fff8a72eab0",
 "builder_grid_100km.csv":"39c0a03bc5b87a9e505f8df84703c27af21a9b403afd5493bf602cd40296a51c",
 "summary.json":"bc67d8682ec28022a1fdadd4f883343974221355177e3bdb1b56b48468926ebb",
}

def read_checked(name):
    p=V32/name
    assert hashlib.sha256(p.read_bytes()).hexdigest()==H[name],name
    return p

@lru_cache(None)
def absence_lut(n):
    # Probability of zero category carriers in m draws without replacement
    # among n species, k of which possess the category.
    out=np.ones((n+1,n+1))
    k=np.arange(n+1)
    for m in range(n):
        out[m+1]=out[m]*np.maximum(n-k-m,0)/(n-m)
    return out

def absence(A,B,q):
    # A is species x cells; B is species x binary built categories.
    m=A[q].sum(0)
    k=B[q].sum(0)
    return absence_lut(len(q))[m[:,None],k[None,:]]

def product(A,B,groups):
    p=np.ones((A.shape[1],B.shape[1]))
    for q in groups:
        p*=absence(A,B,q)
    return p

def groups(t,cols):
    return [np.asarray(q,dtype=int) for q in t.groupby(cols,sort=True).indices.values()]

def selftest():
    from itertools import permutations
    A=np.array([[1,1,0],[1,0,0],[0,1,1],[0,0,1]])
    B=np.array([[1,0,1],[0,1,0],[0,1,1],[0,0,1]])
    q=np.arange(4)
    ans=(1-absence(A,B,q)).sum(1)
    brute=np.mean([((A.T@B[list(p)])>0).sum(1) for p in permutations(q)],axis=0)
    assert np.allclose(ans,brute,atol=1e-12)
    ans=(1-product(A,B,[q[:2],q[2:]])).sum(1)
    brute=np.mean([((A.T@B[list(x)+list(y)])>0).sum(1)
         for x in permutations(q[:2]) for y in permutations(q[2:])],axis=0)
    assert np.allclose(ans,brute,atol=1e-12)

def weight(mask,block):
    # Sum of weights in each represented coarse block is 1 / n_blocks.
    unique,ind,count=np.unique(block[mask],return_inverse=True,return_counts=True)
    out=np.zeros(len(block))
    out[mask]=1/(len(unique)*count[ind])
    assert abs(out.sum()-1)<1e-12
    return out

def run(scale,t,M,d,old_report):
    g,A,_=matrix(t,d,scale)
    b=t.built_n.to_numpy()>0
    t=t[b].reset_index(drop=True)
    B=M[b,1:].astype(np.int64)
    A=A[:,b]
    n=np.asarray(A.sum(1)).ravel()
    keep=n>=2
    g=g.loc[keep].reset_index(drop=True)
    A=np.ascontiguousarray(A[keep].T.toarray(),dtype=np.int64)
    old=pd.read_csv(read_checked(f"builder_grid_{scale}km.csv"))
    assert np.array_equal(g[["ix","iy","block"]].to_numpy(),old[["ix","iy","block"]].to_numpy())
    assert np.array_equal(A.sum(0),old.builders)
    obs=((A.T@B)>0).sum(1)
    assert np.array_equal(obs,old.richness)
    masks={"all":np.ones(len(g),bool),"coverage50":g.coverage.to_numpy()>=.5}
    weights=np.column_stack([weight(m,g.block.to_numpy()) for m in masks.values()])
    parent=groups(t,SCHEMES["budget_fixed"])
    base=(1-product(A,B,parent)).sum(1)
    base_mean=base@weights
    o=obs@weights
    report={"cells":len(g),"blocks":g.block.nunique(),"observed":dict(zip(masks,o.tolist())),
            "budget_exact":dict(zip(masks,base_mean.tolist())),"refinements":{}}
    prev=old_report["scales"][str(scale)]["schemes"]
    def mc_check(scheme,exact):
        for i,k in enumerate(masks):
            key=("all_ge2_builders" if k=="all" else k)+"_richness"
            st=prev[scheme]["stats"][key]
            assert abs(st["observed"]-o[i])<1e-10
            err=abs(st["expected"]-exact[i])
            assert err<=6*st["null_sd"]/np.sqrt(999)+1e-8,(scheme,scale,k,err)
    mc_check("budget_fixed",base_mean)
    g["richness"]=obs
    g["budget_exact"]=base
    for si,(name,col) in enumerate([("geography_budget_fixed","dominant_region"),("genus_budget_fixed","genus")]):
        fixed=[]
        split=[]
        actual=[]
        for q in parent:
            # Refined labels are fixed before looking at any results.
            _,inv=np.unique(t[col].to_numpy()[q],return_inverse=True)
            sub=[q[inv==j] for j in range(inv.max()+1)]
            actual.extend(sub)
            if len(sub)==1 or len(np.unique(B[q],axis=0))==1:
                fixed.extend(sub)
            else:
                split.append((q,tuple(map(len,sub))))
        fixed_p=product(A,B,fixed)
        real=(1-product(A,B,actual)).sum(1)
        real_mean=real@weights
        mc_check(name,real_mean)
        g[name+"_exact"]=real
        g[name+"_mean_shift"]=real-base
        rng=np.random.default_rng(SEED+10*scale+si)
        draws=np.empty((N,len(masks)))
        varied=np.empty(N,dtype=int)
        random_cell_sum=np.zeros(len(g))
        for j in range(N):
            p=fixed_p.copy()
            variable=0
            for q,sizes in split:
                qs=np.split(rng.permutation(q),np.cumsum(sizes)[:-1])
                for z in qs:
                    p*=absence(A,B,z)
                    if len(np.unique(B[z],axis=0))>1:
                        variable+=len(z)
            r=(1-p).sum(1)
            draws[j]=r@weights
            varied[j]=variable
            random_cell_sum+=r
        # Add unchanged variable strata to random and real variable counts.
        fixed_variable=sum(len(q) for q in fixed if len(np.unique(B[q],axis=0))>1)
        varied+=fixed_variable
        real_variable=sum(len(q) for q in actual if len(np.unique(B[q],axis=0))>1)
        assert real_variable==prev[name]["variable_builder_species"]
        g[name+"_random_partition_exact_mean"]=random_cell_sum/N
        summary={}
        for i,k in enumerate(masks):
            v=draws[:,i]
            summary[k]={"exact_budget":float(base_mean[i]),
                        "exact_refined":float(real_mean[i]),
                        "observed":float(o[i]),
                        "refined_minus_budget":float(real_mean[i]-base_mean[i]),
                        "random_partition_mean":float(v.mean()),
                        "random_partition_interval_95":np.quantile(v,[.025,.975]).tolist(),
                        "refined_minus_random_mean":float(real_mean[i]-v.mean()),
                        "lower_reference_tail":float((1+(v<=real_mean[i]+1e-12).sum())/(N+1)),
                        "residual_observed_minus_refined":float(o[i]-real_mean[i])}
        report["refinements"][name]={"parent_strata":len(parent),
             "refined_strata":len(actual),"randomly_split_variable_parent_strata":len(split),
             "actual_variable_species":int(real_variable),
             "random_variable_species_mean":float(varied.mean()),
             "random_variable_species_interval_95":np.quantile(varied,[.025,.975]).tolist(),
             "summary":summary}
        pd.DataFrame(draws,columns=list(masks)).assign(variable_species=varied).to_csv(
            OUT/f"matched_partition_draws_{name}_{scale}.csv",index=False)
        print("FINISHED",scale,name,flush=True)
    g.drop(columns="gi").to_csv(OUT/f"exact_grid_{scale}.csv",index=False)
    return report

def main():
    selftest()
    OUT.mkdir(parents=True,exist_ok=True)
    t,M,d=get_frame()
    old=json.loads(read_checked("summary.json").read_text())
    result={"status":"same_data_geographic_partition_diagnostic",
            "primary":"200 km all V3.2 eligible cells: exact block-weighted expected union richness under actual 60x30 degree dominant region subdivision vs random within-budget-stratum subdivision with identical subgroup sizes",
            "n_random_partitions":N,"seed":SEED,
            "source_member_sha256":H,"scales":{}}
    for scale in (200,100):
        result["scales"][str(scale)]=run(scale,t,M,d,old)
    result["limits"]=[
       "Expected union richness exact for a specified label null, no Monte Carlo permutations needed.",
       "Random subdivision reference matches every subgroup size, not actual geographic autocorrelation, trait-variable species or all features of permutation variance.",
       "Reference tail is a partition diagnostic, not evidence of causal geographic filtering or a new independent replication.",
       "Genus split, 100 km and >=50% coverage secondary; same historical incomplete data.",
       "No direct ecology of nest supply, physical equivalence or recipient outcomes."]
    (OUT/"summary.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("GEOGRAPHIC_POOLS_RESULT "+json.dumps(result,allow_nan=False),flush=True)

if __name__=="__main__":
    main()
