#!/usr/bin/env python3
"""V4.0.1: audit source precision-code mismatch and replay frozen scale test.
gms->dms is a documented linguistic interpretation, NOT author confirmation.
"""
import hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
import architecture_observed_scale_v4_0 as v40

OUT=Path("results/v4.0.1")
OLD=Path("scratch/v40/summary.json")
OLD_SHA="d1414abfb3ca9293bed6aa753c355b7adb8bb6bec5233c4436d4c85ffd6c1f5e"

def eligible(site,keys,A,t):
    kn=np.array([k in t.index for k in keys])
    tb=t.loc[np.array(keys)[kn]]
    nknown=np.asarray(A[:,kn].sum(1)).ravel()
    nbuild=np.asarray(A[:,kn][:,tb.built_n.to_numpy()>0].sum(1)).ravel()
    valid=pd.to_numeric(site.latitude,errors="coerce").between(-90,90)&pd.to_numeric(site.longitude,errors="coerce").between(-180,180)
    bio=(nknown>=5)&(nbuild>=2)&valid.to_numpy()
    precision=site.coordinate_precision.str.strip().str.lower()
    idx=np.flatnonzero(bio&precision.isin(["dms","dd","utm"]).to_numpy())
    return idx,bio

def compare(a,b):
    # Independent replay uses frozen data, same script, same seeds.
    # Floating differences across package versions are tolerated.
    for k in ("eligible_sites","n_pools","n_selected_sites","n_distinct_references","n_variable_strata","n_variable_builder_species"):
        assert a[k]==b[k],(k,a[k],b[k])
    for m in b["metrics"]:
        for k in ("site_mean","pooled","pooling_gain"):
            for f in ("observed","expected","delta","p_lower","p_upper","null_sd"):
                assert abs(a["metrics"][m][k][f]-b["metrics"][m][k][f])<1e-10,(m,k,f)

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    v40.OUT=OUT
    raw=OLD.read_bytes()
    assert hashlib.sha256(raw).hexdigest()==OLD_SHA
    old=json.loads(raw)
    data,meta=v40.acquire()
    assert meta["sha256"]==old["source"]["sha256"]
    assert meta["member_sha256"]==old["source"]["member_sha256"]
    site,keys,A,t,tx,labels,audit=v40.frame(data)
    assert audit==old["audit"]
    strict,bio=eligible(site,keys,A,t)
    replay=v40.run(site,keys,A,t,labels,200,True,"strict_replay",strict)
    compare(replay,old["results"]["exact_200_3sites"])
    code=site.coordinate_precision.str.strip().str.lower()
    counts={}
    for k in sorted(code.unique()):
        m=code.eq(k).to_numpy()
        counts[k]={"anuran_sites":int(m.sum()),"biological_and_coordinate_gate":int((m&bio).sum()),
                   "included_strict":int(np.isin(np.arange(len(site)),strict)[m].sum())}
    # Pre-specified alternative interpretation of the source's Portuguese code.
    # Keep gm, NA, and any unrecognized label excluded. No coordinate changes.
    expanded=site.copy()
    expanded["coordinate_precision"]=code.replace({"gms":"dms"})
    idx,bio2=eligible(expanded,keys,A,t)
    assert np.array_equal(bio,bio2) and set(strict)<=set(idx)
    new=np.setdiff1d(idx,strict)
    assert (code.iloc[new]=="gms").all()
    for k in counts:
        counts[k]["included_gms_interpretation"]=int((code.iloc[idx]==k).sum())
    report={"status":"precision_code_interpretation_sensitivity",
       "source":meta,"audit":audit,"coordinate_code_audit":counts,
       "strict_replay":replay,"new_eligible_sites":len(new),
       "metadata":"https://mauriciovancine.github.io/pdf/2018-vancine-etal-metadata.pdf",
       "interpretation":"Source gms treated as Portuguese equivalent of metadata dms; not author-confirmed. gm/NA remain excluded.",
       "primary":"Same frozen 200 km three-reference pooling contrast as V4.0, with gms included under stated assumption; strict replay preserved.",
       "results":{},
       "limits":["Post-hoc metadata interpretation after a support failure; not an independent new data set.",
         "No change in eligibility thresholds, site selection, null, seeds or support gates.",
         "Coordinate corrections by source authors do not establish exact site positions. Survey inventories do not directly measure constructed structures.",
         "Report all results, including unsupported contrasts. Do not equate a label interpretation with verified coordinate accuracy."]}
    for scale,cap,key,T in [(200,True,"gms_exact",t),(100,True,"gms_exact",t),
                           (200,False,"gms_exact",t),(200,True,"gms_author_alias",tx)]:
        k=f"{key}_{scale}_{'3sites' if cap else 'allrefs'}"
        report["results"][k]=v40.run(expanded,keys,A,T,labels,scale,cap,key,idx)
        print("FINISHED",k,flush=True)
    (OUT/"summary.json").write_text(json.dumps(report,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
    print("PRECISION_CODE_RESULT",json.dumps({k:v.get("metrics") for k,v in report["results"].items()},allow_nan=False),flush=True)
if __name__=="__main__":main()
