#!/usr/bin/env python3
"""V3.5: range-scale precipitation as a possible correlate of foam placement.
Not causal climate attribution, independent replication, or observed nest supply."""
import hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
from builder_redundancy_v3_2 import get_frame,matrix,SCHEMES,LABELS
from architecture_geographic_pools_v3_3 import product,groups,weight,selftest
from architecture_pool_attribution_v3_4 import conditional_reference,subgroup
from global_range_v1_4 import rainfall,PROVENANCE

OUT=Path("results/v3.5")
N=499
SEED=20261205
V34=Path("scratch/v34/summary.json")
H="8683820cc049be10f3517b61753f3d52a2bdf7ad823cf37952e9cbbe428e1c78"
CATS=LABELS[1:]

def attach_rain(t,d):
    # Reuse V1.4's validated GPCP decoding and native 2.5 degree bins.
    # Source file can change as additional months are published; freeze provenance
    # of the actual file and the extracted 2010–2021 climate cells.
    r=d[d.species.isin(t.species)].copy()
    c,meta=rainfall(r)
    c=c.sort_values(["x","y"]).reset_index(drop=True)
    c.to_csv(OUT/"native_rainfall_cells.csv",index=False,float_format="%.12g")
    meta["extracted_cells_sha256"]=hashlib.sha256((OUT/"native_rainfall_cells.csv").read_bytes()).hexdigest()
    r=r.merge(c,on=["x","y"],how="left",validate="many_to_one")
    r["w"]=np.cos(np.deg2rad(r.y))
    ok=np.isfinite(r.rain_annual_mm)&(r.rain_annual_mm>0)&np.isfinite(r.rain_month_cv)&(r.rain_month_cv>=0)
    r["valid_weight"]=r.w.where(ok,0)
    r["rain_w"]=(r.w*r.rain_annual_mm).where(ok,0)
    r["cv_w"]=(r.w*r.rain_month_cv).where(ok,0)
    s=r.groupby("species").agg(w=("w","sum"),valid=("valid_weight","sum"),rain=("rain_w","sum"),cv=("cv_w","sum"))
    s["rain_coverage"]=s.valid/s.w
    s["annual_mm"]=s.rain/s.valid.replace(0,np.nan)
    s["seasonality_cv"]=s.cv/s.valid.replace(0,np.nan)
    t=t.merge(s[["rain_coverage","annual_mm","seasonality_cv"]],left_on="species",right_index=True,how="left",validate="one_to_one",sort=False)
    assert t.species.is_monotonic_increasing
    # Fixed physical bins: annual precipitation doubles at boundaries 500*2**k;
    # monthly CV intervals of width 0.5. At least 95% area-weighted climate coverage.
    # Missing climate freezes the species individually, never treated as dry.
    good=(t.rain_coverage>=.95)&np.isfinite(t.annual_mm)&(t.annual_mm>0)&np.isfinite(t.seasonality_cv)
    t["rain_bin"]="missing:"+t.species
    t.loc[good,"rain_bin"]=(np.floor(np.log2(t.loc[good,"annual_mm"]/500)).astype(int).astype(str)
                           +"_"+np.floor(t.loc[good,"seasonality_cv"]/.5).astype(int).astype(str))
    t["rain_supported"]=good
    # Whole fixed frame retained; guard against misleading conclusions with missing source coverage.
    assert good[t.built_n>0].mean()>=.95,"<95% of builders have supported precipitation summaries"
    t[["species","family_as_used","genus","dominant_region","built_n","total_n","portfolio","rain_coverage","annual_mm","seasonality_cv","rain_bin","rain_supported"]].to_csv(OUT/"species_rainfall.csv",index=False)
    meta["builder_n"]=int((t.built_n>0).sum())
    meta["builder_rain_supported"]=int((good&(t.built_n>0)).sum())
    return t,meta

def run(scale,t,M,d,old):
    g,A,_=matrix(t,d,scale)
    b=t.built_n.to_numpy()>0
    t=t[b].reset_index(drop=True)
    B=M[b,1:].astype(np.int64)
    A=A[:,b]
    n=np.asarray(A.sum(1)).ravel()
    keep=n>=2
    g=g.loc[keep].reset_index(drop=True)
    A=np.ascontiguousarray(A[keep].T.toarray(),dtype=np.int64)
    obs=((A.T@B)>0).sum(1)
    masks={"all":np.ones(len(g),bool),"coverage50":g.coverage.to_numpy()>=.5}
    W=np.column_stack([weight(m,g.block.to_numpy()) for m in masks.values()])
    budget=SCHEMES["budget_fixed"]
    genus=SCHEMES["genus_budget_fixed"]
    geography=SCHEMES["geography_budget_fixed"]
    joint=list(dict.fromkeys(genus+["dominant_region"]))
    specs={"budget":budget,"genus":genus,"geography":geography,"joint":joint,
           "budget_rain":budget+["rain_bin"],"genus_rain":genus+["rain_bin"],
           "geography_rain":geography+["rain_bin"],"joint_rain":joint+["rain_bin"]}
    ss={k:groups(t,v) for k,v in specs.items()}
    ex={k:1-product(A,B,v) for k,v in ss.items()}
    old=old["scales"][str(scale)]
    assert len(g)==old["cells"] and g.block.nunique()==old["blocks"]
    assert np.allclose(obs@W,[old["observed"][m] for m in masks],atol=1e-10,rtol=0)
    for k in ("budget","genus","geography","joint"):
        assert np.allclose(ex[k].sum(1)@W,[old["expectations"][k][m] for m in masks],atol=1e-10,rtol=0)
    result={"cells":len(g),"blocks":g.block.nunique(),
            "observed":dict(zip(masks,(obs@W).tolist())),
            "expectations":{k:dict(zip(masks,(p.sum(1)@W).tolist())) for k,p in ex.items()},
            "references":{}}
    pairs=[("genus","genus_rain","rain_bin"),
           ("budget","budget_rain","rain_bin"),
           ("genus_rain","joint_rain","dominant_region"),
           ("joint","joint_rain","rain_bin"),
           ("budget_rain","geography_rain","dominant_region"),
           ("geography","geography_rain","rain_bin")]
    rows=[]
    for i,(x,y,col) in enumerate(pairs):
        actual=[z for q in ss[x] for z in subgroup(q,t[col].to_numpy())]
        assert {tuple(sorted(q)) for q in actual}=={tuple(sorted(q)) for q in ss[y]}
        v,var,var_real,split=conditional_reference(A,B,t,ss[x],col,W,actual,SEED+scale*10+i)
        p=ex[x].sum(1)@W; q=ex[y].sum(1)@W
        key=x+"_to_"+y
        ref={"nontrivially_split_variable_strata":split,"actual_variable_species":int(var_real),
             "random_variable_species_mean":float(var.mean()),"subsets":{}}
        for j,m in enumerate(masks):
            a=v[:,j]
            ref["subsets"][m]={"parent":float(p[j]),"refined":float(q[j]),"shift":float(q[j]-p[j]),
               "random_mean":float(a.mean()),"random_sd":float(a.std(ddof=1)),
               "random_interval_95":np.quantile(a,[.025,.975]).tolist(),
               "actual_minus_random":float(q[j]-a.mean()),
               "lower_reference_tail":float((1+sum(a<=q[j]+1e-12))/(N+1)),
               "category_shifts":dict(zip(CATS,(W[:,j]@(ex[y]-ex[x])).tolist()))}
        result["references"][key]=ref
        pd.DataFrame(v,columns=list(masks)).assign(variable_species=var).to_csv(OUT/f"draws_{key}_{scale}.csv",index=False)
        print("FINISHED",scale,key,flush=True)
    # Audit every variable parent stratum actually subdivided by geography after genus;
    # preserve all species and all cells, omit only that stratum's geographic refinement.
    geo=t.dominant_region.to_numpy()
    for i,q in enumerate(ss["genus"]):
        sub=subgroup(q,geo)
        if len(sub)<=1 or len(np.unique(B[q],axis=0))<=1:
            continue
        alt=[]
        for j,z in enumerate(ss["genus"]):
            alt.extend([z] if j==i else subgroup(z,geo))
        a=(1-product(A,B,alt)).sum(1)@W
        joint_mean=ex["joint"].sum(1)@W
        entry={"stratum":i,"family":str(t.family_as_used.iloc[q[0]]),
               "genus":str(t.genus.iloc[q[0]]),"range_bin":int(t.range_bin.iloc[q[0]]),
               "n_species":len(q),"n_geographic_subgroups":len(sub),
               "n_rain_bins":int(t.rain_bin.iloc[q].nunique()),
               "cells_with_any_species":int((A[q].sum(0)>0).sum()),
               "leave_unsplit_joint_expectation":dict(zip(masks,a.tolist())),
               "change_when_geography_omitted":dict(zip(masks,(a-joint_mean).tolist()))}
        rows.append(entry)
    result["genus_geography_stratum_audit"]=rows
    return result

def main():
    selftest()
    OUT.mkdir(parents=True,exist_ok=True)
    assert hashlib.sha256(V34.read_bytes()).hexdigest()==H
    old=json.loads(V34.read_text())
    t,M,d=get_frame()
    t,meta=attach_rain(t,d)
    report={"status":"same_data_precipitation_pool_diagnostic",
       "primary":"200 km, all eligible cells: genus-budget to genus-budget + fixed range-scale annual precipitation and seasonality bins, actual vs 499 matched-size random splits",
       "secondary":"geography refinement after rainfall, rainfall after geography; family budget sensitivity, 100 km and coverage50; omit one informative genus-geography stratum at a time",
       "n_random_partitions":N,"seed":SEED,"precipitation":meta,"provenance":PROVENANCE,
       "source_v34_summary_sha256":H,"scales":{}}
    for scale in (200,100):report["scales"][str(scale)]=run(scale,t,M,d,old)
    report["limits"]=["Historical range summaries, not conditions at nests or in breeding season.",
      "GPCP 2.5 degree precipitation; no temperature, soil moisture, microhabitat or phylogenetic model.",
      "Fixed bins and matched-size reference are conditional diagnostics; nested refinements can lose exchangeability. A null result does not exclude climatic mechanisms.",
      "Same incomplete species traits/ranges; no independent replication, actual structure supply or recipient data."]
    (OUT/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("RAIN_POOL_RESULT "+json.dumps(report,allow_nan=False),flush=True)

if __name__=="__main__": main()
