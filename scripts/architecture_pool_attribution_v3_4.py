#!/usr/bin/env python3
"""V3.4: exact category/family attribution and joint geographic-genus pool diagnostics.
Same source data as V3.1–3.3, no independent replication or causal claims."""
import hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
from builder_redundancy_v3_2 import get_frame,matrix,SCHEMES,LABELS
from architecture_geographic_pools_v3_3 import absence,product,groups,weight,selftest

OUT=Path("results/v3.4")
ROOT=Path("scratch/v33")
N=499
SEED=20261204
H={200:"6324ba8dd71e183c1764566456fc7f845d17791f331dacc3b49b60e49e02c0aa",
   100:"a62a803c2936d4b442efa5551d555492eebe8edc1da183d73a703179d29f4930"}
CATS=LABELS[1:]

def shapley(P,Q):
    # Exact integral of marginal effects for product of independently shuffled
    # family-specific absence probabilities. For F families, integrand degree F-1.
    # Negative sign converts absence into presence. No division by probabilities.
    F=len(P)
    nodes,w=np.polynomial.legendre.leggauss((F+1)//2)
    out=np.zeros_like(P)
    for t,v in zip((nodes+1)/2,w/2):
        R=(1-t)*P+t*Q
        pre=[np.ones_like(R[0])]
        for x in R: pre.append(pre[-1]*x)
        post=np.ones_like(R[0])
        for j in reversed(range(F)):
            out[j]+=v*(P[j]-Q[j])*pre[j]*post
            post*=R[j]
    assert np.allclose(out.sum(0),P.prod(0)-Q.prod(0),atol=1e-11,rtol=0)
    return out

def test_shapley():
    from itertools import permutations
    P=np.array([[[.3,.8]],[[.6,0.]],[[1.,.7]]])
    Q=np.array([[[.9,.2]],[[.4,.5]],[[.8,0.]]])
    x=shapley(P,Q)
    ref=np.zeros_like(P)
    for seq in permutations(range(len(P))):
        R=P.copy()
        for j in seq:
            before=R.prod(0)
            R[j]=Q[j]
            ref[j]+=before-R.prod(0)
    assert np.allclose(x,ref/6,atol=1e-12)

def subgroup(q,labels):
    _,inv=np.unique(labels[q],return_inverse=True)
    return [q[inv==j] for j in range(inv.max()+1)]

def conditional_reference(A,B,t,parent,col,weights,actual,seed):
    fixed=[]; split=[]
    labels=t[col].to_numpy()
    for q in parent:
        sub=subgroup(q,labels)
        if len(sub)==1 or len(np.unique(B[q],axis=0))==1:
            fixed.extend(sub)
        else:
            split.append((q,tuple(map(len,sub))))
    fixed_p=product(A,B,fixed)
    fixed_var=sum(len(q) for q in fixed if len(np.unique(B[q],axis=0))>1)
    actual_var=sum(len(q) for q in actual if len(np.unique(B[q],axis=0))>1)
    rng=np.random.default_rng(seed)
    draws=np.empty((N,weights.shape[1]))
    varied=np.empty(N,dtype=int)
    for j in range(N):
        p=fixed_p.copy()
        n=fixed_var
        for q,sizes in split:
            for z in np.split(rng.permutation(q),np.cumsum(sizes)[:-1]):
                p*=absence(A,B,z)
                if len(np.unique(B[z],axis=0))>1: n+=len(z)
        draws[j]=(1-p).sum(1)@weights
        varied[j]=n
    return draws,varied,actual_var,len(split)

def run(scale,t,M,d):
    g,A,_=matrix(t,d,scale)
    b=t.built_n.to_numpy()>0
    t=t[b].reset_index(drop=True)
    B=M[b,1:].astype(np.int64)
    A=A[:,b]
    n=np.asarray(A.sum(1)).ravel()
    keep=n>=2
    g=g.loc[keep].reset_index(drop=True)
    A=np.ascontiguousarray(A[keep].T.toarray(),dtype=np.int64)
    p=ROOT/f"exact_grid_{scale}.csv"
    assert hashlib.sha256(p.read_bytes()).hexdigest()==H[scale]
    old=pd.read_csv(p)
    assert np.array_equal(g[["ix","iy","block"]].to_numpy(),old[["ix","iy","block"]].to_numpy())
    obs=(A.T@B)>0
    assert np.array_equal(obs.sum(1),old.richness)
    masks={"all":np.ones(len(g),bool),"coverage50":g.coverage.to_numpy()>=.5}
    weights=np.column_stack([weight(m,g.block.to_numpy()) for m in masks.values()])
    strata={
      "budget":groups(t,SCHEMES["budget_fixed"]),
      "geography":groups(t,SCHEMES["geography_budget_fixed"]),
      "genus":groups(t,SCHEMES["genus_budget_fixed"]),
      "joint":groups(t,list(dict.fromkeys(SCHEMES["genus_budget_fixed"]+["dominant_region"])))}
    expected={k:1-product(A,B,v) for k,v in strata.items()}
    for k,col in [("budget","budget_exact"),("geography","geography_budget_fixed_exact"),("genus","genus_budget_fixed_exact")]:
        assert np.allclose(expected[k].sum(1),old[col],atol=1e-10,rtol=0),(scale,k)
    fam=t.family_as_used.to_numpy()
    families=sorted(set(fam))
    F={}
    for key,ss in strata.items():
        assert all(len(set(fam[q]))==1 for q in ss)
        F[key]=np.stack([product(A,B,[q for q in ss if fam[q[0]]==f]) for f in families])
        assert np.allclose(1-F[key].prod(0),expected[key],atol=1e-12)
    summary={"cells":len(g),"blocks":g.block.nunique(),"families":families,
             "observed":dict(zip(masks,(obs.sum(1)@weights).tolist())),
             "expectations":{k:dict(zip(masks,(v.sum(1)@weights).tolist())) for k,v in expected.items()},
             "contrasts":{}}
    category_rows=[]; family_rows=[]; block_rows=[]
    for x,y in [("budget","geography"),("budget","genus"),("genus","joint"),("geography","joint")]:
        key=x+"_to_"+y
        delta=expected[y]-expected[x]
        contrib=shapley(F[x],F[y])
        assert np.allclose(contrib.sum(0),delta,atol=1e-11,rtol=0)
        for i,m in enumerate(masks):
            w=weights[:,i]
            cat=w@delta
            fc=np.einsum("fck,c->fk",contrib,w)
            assert np.allclose(fc.sum(0),cat,atol=1e-11)
            for j,c in enumerate(CATS):
                category_rows.append(dict(contrast=key,subset=m,category=c,delta=float(cat[j]),
                      expected_before=float(w@expected[x][:,j]),expected_after=float(w@expected[y][:,j]),
                      observed_presence=float(w@obs[:,j])))
                for k,f in enumerate(families):
                    family_rows.append(dict(contrast=key,subset=m,family=f,category=c,shapley=float(fc[k,j])))
            summary["contrasts"].setdefault(key,{})[m]={
                 "total_delta":float(cat.sum()),
                 "category_delta":dict(zip(CATS,cat.tolist())),
                 "family_shapley":dict(zip(families,fc.sum(1).tolist()))}
            for blk in sorted(set(g.loc[masks[m],"block"])):
                q=masks[m]&(g.block.to_numpy()==blk)
                block_rows.append(dict(contrast=key,subset=m,block=blk,cells=int(q.sum()),
                                       delta=float(delta[q].sum(1).mean())))
    summary["conditional_references"]={}
    for i,(parent,col) in enumerate([("genus","dominant_region"),("geography","genus")]):
        key=parent+"_to_joint"
        # Group membership (not arbitrary group order) must match actual intersection.
        actual=[s for q in strata[parent] for s in subgroup(q,t[col].to_numpy())]
        assert {tuple(sorted(q)) for q in actual}=={tuple(sorted(q)) for q in strata["joint"]}
        draws,varied,var_actual,n_split=conditional_reference(
            A,B,t,strata[parent],col,weights,actual,SEED+scale*10+i)
        base=expected[parent].sum(1)@weights
        real=expected["joint"].sum(1)@weights
        report={"actual_variable_species":int(var_actual),"random_variable_species_mean":float(varied.mean()),
                "random_variable_species_interval_95":np.quantile(varied,[.025,.975]).tolist(),
                "randomly_split_variable_parent_strata":n_split,"subsets":{}}
        for j,m in enumerate(masks):
            v=draws[:,j]
            report["subsets"][m]={"parent_exact":float(base[j]),"joint_exact":float(real[j]),
                "actual_shift":float(real[j]-base[j]),"random_mean":float(v.mean()),
                "random_interval_95":np.quantile(v,[.025,.975]).tolist(),
                "actual_minus_random":float(real[j]-v.mean()),
                "lower_reference_tail":float((1+sum(v<=real[j]+1e-12))/(N+1)),
                "reference_sd":float(v.std(ddof=1))}
        summary["conditional_references"][key]=report
        pd.DataFrame(draws,columns=list(masks)).assign(variable_species=varied).to_csv(
            OUT/f"joint_draws_{key}_{scale}.csv",index=False)
    pd.DataFrame(category_rows).to_csv(OUT/f"category_{scale}.csv",index=False)
    pd.DataFrame(family_rows).to_csv(OUT/f"family_category_shapley_{scale}.csv",index=False)
    pd.DataFrame(block_rows).to_csv(OUT/f"block_{scale}.csv",index=False)
    print("FINISHED",scale,flush=True)
    return summary

def main():
    selftest();test_shapley()
    OUT.mkdir(parents=True,exist_ok=True)
    t,M,d=get_frame()
    result={"status":"same_data_pool_attribution",
       "primary":"200 km all fixed eligible cells, exact geography refinement after genus conditioning, lower reference tail vs 499 within-genus-budget random partitions of matched subgroup sizes; report exchangeability and null degeneracy",
       "n_random_partitions":N,"seed":SEED,"source_v33_member_sha256":H,"scales":{}}
    for scale in (200,100): result["scales"][str(scale)]=run(scale,t,M,d)
    result["limits"]=["Category and Shapley family attribution decompose exact conditional expectations; not causal effects or physical functional equivalence.",
       "Genus conditioning is a coarse taxonomic proxy, not a species-level phylogenetic model.",
       "Matched partitions match subgroup sizes, not variable trait counts or all spatial dependencies.",
       "All scales and contrasts use the same incomplete historical frame; secondary diagnostics are descriptive.",
       "No direct structural density, recipient response or fertilization measurements."]
    (OUT/"summary.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("POOL_ATTRIBUTION_RESULT",json.dumps(result,allow_nan=False),flush=True)

if __name__=="__main__": main()
