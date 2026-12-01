#!/usr/bin/env python3
"""V3.2: condition on the identities and repertoire sizes of documented builders.
No inference about realized construction, density, ecological function or recipients.
Uses the verified V3.1 portfolio and grid artifacts, and the same frozen range data.
"""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from biogenic_architecture_v3_1 import LABELS, TR, INV, shuff, block_mean
from global_range_v1_4 import read_ranges, PROVENANCE

ROOT = Path("scratch/v31")
OUT = Path("results/v3.2")
N = 999
SEED = 20261202
HASH = {
    "species_portfolios.csv": "78e047448657c667731c1ab7b86a69b1a6a0bfc222bbb01dad6e2cc2ca0e0fea",
    "architecture_grid_200km.csv": "ed1d7135a30058d4924df660954c1bd5b7d12932985d2210515807d3f3765ae4",
    "architecture_grid_100km.csv": "ac72e747c5a2e3a72958547ecb5b47e6670225232a23e1554d65faca384ea7c7",
}
SCHEMES = {
    "builder_fixed": ["family_as_used", "range_bin"],
    "budget_fixed": ["family_as_used", "range_bin", "built_n", "total_n"],
    "genus_budget_fixed": ["family_as_used", "genus", "range_bin", "built_n", "total_n"],
    "geography_budget_fixed": ["family_as_used", "range_bin", "built_n", "total_n", "dominant_region"],
}
METRICS = ["richness", "effective_types_builders_only", "shared_types_per_builder_pair"]

def read_checked(name):
    p = ROOT / name
    assert hashlib.sha256(p.read_bytes()).hexdigest() == HASH[name], name
    return pd.read_csv(p)

def get_frame():
    t = read_checked("species_portfolios.csv")
    assert len(t) == 1698 and t.species.is_unique and t.species.is_monotonic_increasing
    M = np.array([[int(k in set(s.split(";"))) for k in LABELS] for s in t.portfolio], dtype=int)
    assert np.array_equal(M.sum(1), t.portfolio.str.split(";").str.len())
    t["built_n"] = M[:, 1:].sum(1)
    t["total_n"] = M.sum(1)
    t["genus"] = t.species.str.split().str[0]
    assert (t.built_n > 0).sum() == 439
    assert np.array_equal(t.built_n > 0, t.documented_construction_any)
    d, _ = read_ranges()
    d = d[d.y.between(-86, 86)].copy()
    assert d.species.nunique() == 6393
    assert np.array_equal(t.species.map(d.groupby("species").size()), t.range_native_n)
    assert np.array_equal(np.floor(np.log10(t.range_native_n)).astype(int), t.range_bin)
    # Coarse range-location proxy, calculated without structural labels; tie broken lexically.
    # This is not an environmental or phylogenetic control.
    r = d[d.species.isin(t.species)].copy()
    r["region"] = (np.floor((r.x + 180)/60).astype(int).astype(str) + "_" +
                   np.floor((r.y + 90)/30).astype(int).astype(str))
    dom = (r.groupby(["species","region"]).size().rename("n").reset_index()
           .sort_values(["species","n","region"], ascending=[True,False,True])
           .drop_duplicates("species").set_index("species").region)
    t["dominant_region"] = t.species.map(dom)
    assert t.dominant_region.notna().all()
    return t, M, d

def matrix(t, d, scale):
    # Reconstruct the V3.1 occupancy matrix and verify against the archived grid.
    a = d[["species"]].copy()
    x, y = TR.transform(d.x.to_numpy(), d.y.to_numpy())
    a["ix"] = np.floor(x/(scale*1000)).astype(int)
    a["iy"] = np.floor(y/(scale*1000)).astype(int)
    a = a.drop_duplicates()
    alln = a.groupby(["ix","iy"]).size().rename("all_range_species")
    known = a.merge(t[["species"]].assign(si=np.arange(len(t))), on="species", validate="many_to_one")
    g = (known.groupby(["ix","iy"]).size().rename("known_species").to_frame()
         .join(alln).reset_index())
    g = g[g.known_species >= 5].sort_values(["ix","iy"]).reset_index(drop=True)
    g["coverage"] = g.known_species/g.all_range_species
    g["lon"], g["lat"] = INV.transform((g.ix+.5)*scale*1000, (g.iy+.5)*scale*1000)
    g["block"] = (np.floor((g.lon+180)/30).astype(int).astype(str) + "_" +
                  np.floor((g.lat+90)/20).astype(int).astype(str))
    g["gi"] = np.arange(len(g))
    w = known.merge(g[["ix","iy","gi"]], on=["ix","iy"], validate="many_to_one")
    A = csr_matrix((np.ones(len(w),dtype=int),(w.gi,w.si)),shape=(len(g),len(t)))
    old = read_checked(f"architecture_grid_{scale}km.csv")
    for k in ("ix","iy","known_species","all_range_species","block"):
        assert np.array_equal(g[k],old[k]), (scale,k)
    assert np.allclose(g.coverage,old.coverage,atol=1e-12,rtol=0)
    return g, A, old

def metrics(A, B, n):
    C = A @ B
    k = B.sum(1)
    W = A @ (B/k[:,None])
    P = W/n[:,None]
    # Pairwise statistic counts shared states per unordered distinct-species pair;
    # multiple shared states can yield values >1. No within-species terms.
    pairs = n*(n-1)/2
    return np.column_stack([(C>0).sum(1), 1/(P*P).sum(1), (C*(C-1)/2).sum(1)/pairs])

def selftest():
    A=csr_matrix(np.array([[1,1,1],[1,1,0]]))
    B=np.array([[1,0],[1,0],[0,1]])
    x=metrics(A,B,np.array([3,2]))
    assert np.allclose(x, [[2,1.8,1/3],[1,1,1]])
    # Same builder count and type budget, different overlap.
    assert np.array_equal(B.sum(1),B[[0,2,1]].sum(1))
    assert metrics(A,B[[0,2,1]],np.array([3,2]))[1,0]==2

def analyze(t, M, d, scale):
    g, A, old = matrix(t,d,scale)
    P = (A @ (M/M.sum(1)[:,None]))/g.known_species.to_numpy()[:,None]
    assert np.allclose(P,old[["state_"+k for k in LABELS]].to_numpy(),atol=1e-10,rtol=0)
    b = t.built_n.to_numpy()>0
    B = M[b,1:]
    t = t[b].reset_index(drop=True)
    A = A[:,b]
    n = np.asarray(A.sum(1)).ravel()
    eligible = n>=2
    g = g.loc[eligible].reset_index(drop=True)
    A, n = A[eligible], n[eligible]
    g["builders"] = n
    g["built_type_incidences"] = A @ t.built_n.to_numpy()
    g["constructed_mass"] = A @ (t.built_n/t.total_n).to_numpy()
    obs = metrics(A,B,n)
    assert np.array_equal(obs[:,0],old.loc[eligible,"architecture_richness"])
    for j,k in enumerate(METRICS):
        g[k] = obs[:,j]
    g["redundant_type_incidences"] = g.built_type_incidences-g.richness
    blocks = g.block.to_numpy()
    masks = {"all_ge2_builders":np.ones(len(g),bool),
             "coverage50":g.coverage.to_numpy()>=.5,
             "ge3_builders":n>=3}
    masks = {k:m for k,m in masks.items() if m.any()}
    def agg(st):
        return np.array([block_mean(st[m,j],blocks[m]) for m in masks.values()
                         for j in range(len(METRICS))])
    obs_s = agg(obs)
    keys = [a+"_"+k for a in masks for k in METRICS]
    reports = {}
    for si,(name,cols) in enumerate(SCHEMES.items()):
        groups = [np.asarray(q) for q in t.groupby(cols,sort=True).indices.values()]
        var = [q for q in groups if len(np.unique(B[q],axis=0))>1]
        movable = np.zeros(len(t),dtype=int)
        for q in var:
            movable[q] = 1
        g[name+"_variable_builder_species"] = A @ movable
        rng=np.random.default_rng(SEED+scale*10+si)
        sums=np.zeros_like(obs)
        vals=np.empty((N,len(keys)))
        for i in range(N):
            perm=shuff(rng,groups,np.arange(len(t)))
            # Row identities (and thus builder occupancy) never change.
            if name != "builder_fixed":
                assert np.array_equal(t.built_n.to_numpy(),t.built_n.to_numpy()[perm])
                assert np.array_equal(t.total_n.to_numpy(),t.total_n.to_numpy()[perm])
            st=metrics(A,B[perm],n)
            sums+=st
            vals[i]=agg(st)
        mu=sums/N
        for j,k in enumerate(METRICS):
            g[name+"_expected_"+k]=mu[:,j]
            g[name+"_delta_"+k]=obs[:,j]-mu[:,j]
        stats={}
        for j,k in enumerate(keys):
            v=vals[:,j];o=obs_s[j]
            lo=float((1+(v<=o+1e-12).sum())/(N+1))
            hi=float((1+(v>=o-1e-12).sum())/(N+1))
            stats[k]={"observed":float(o),"expected":float(v.mean()),
                      "delta":float(o-v.mean()),"null_sd":float(v.std(ddof=1)),
                      "null_interval_95":np.quantile(v,[.025,.975]).tolist(),
                      "p_lower":lo,"p_upper":hi,"p_two_sided":min(1.,2*min(lo,hi))}
        delta=obs[:,0]-mu[:,0]
        bm=pd.DataFrame({"block":blocks,"delta":delta}).groupby("block").delta.mean()
        loo=[float(bm.drop(q).mean()) for q in bm.index] if len(bm)>1 else []
        reports[name]={"strata":len(groups),"variable_strata":len(var),
                      "variable_builder_species":int(movable.sum()),
                      "variable_families":sorted(t.loc[movable>0,"family_as_used"].unique().tolist()),
                      "cells_with_variable_builder":int((g[name+"_variable_builder_species"]>0).sum()),
                      "blocks_with_variable_builder":int(g.loc[g[name+"_variable_builder_species"]>0,"block"].nunique()),
                      "stats":stats,
                      "block_deltas":{k:float(v) for k,v in bm.items()},
                      "loo_delta_range":[min(loo),max(loo)] if loo else None}
        print("FINISHED",scale,name,flush=True)
    g.drop(columns="gi").to_csv(OUT/f"builder_grid_{scale}km.csv",index=False)
    return {"v31_cells":len(old),"eligible_cells":len(g),"blocks":g.block.nunique(),
            "subsets":{k:{"cells":int(m.sum()),"blocks":len(set(blocks[m]))} for k,m in masks.items()},
            "schemes":reports}

def main():
    selftest()
    OUT.mkdir(parents=True,exist_ok=True)
    t,M,d=get_frame()
    report={"status":"conditional_builder_redundancy_followup",
            "primary":"200 km, >=2 documented builders and >=5 trait-known species, family x log10 range bin x number of built states x total state count, block-balanced richness, two-sided permutation p",
            "permutations_per_scheme":N,"seed":SEED,"source_member_sha256":HASH,
            "range_provenance":PROVENANCE,"scales":{}}
    for s in (200,100):
        report["scales"][str(s)]=analyze(t,M,d,s)
    (OUT/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("BUILDER_RESULT "+json.dumps(report,allow_nan=False),flush=True)

if __name__=="__main__":
    main()
