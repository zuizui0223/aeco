#!/usr/bin/env python3
"""V3.6: raw-source reconciliation and uncertainty-exclusion diagnostic.
Do not convert missing/uncertain traits into non-builder labels."""
import hashlib,io,json
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd
from openpyxl import load_workbook
from global_acquisition_v1_3 import SOURCES,request
from builder_redundancy_v3_2 import get_frame,matrix,SCHEMES,LABELS
from architecture_geographic_pools_v3_3 import product,groups,weight,selftest
from architecture_pool_attribution_v3_4 import conditional_reference,subgroup

OUT=Path("results/v3.6")
N=499
SEED=20261206
CSV_HASH="dbf2eff9d9f4a476dcaef3c1a5c2f00e05859a93b14e582cde9e26630af0af43"
WORKBOOK_HASH="3ec2b6ab0d457cf6bcd4bcbabd7bf51aa2ea3f1ec898d297f1f68a46a883b964"

def raw_audit():
    p=Path("scratch/v3.0_traits/nunes2021_traits.csv")
    assert hashlib.sha256(p.read_bytes()).hexdigest()==CSV_HASH
    t=pd.read_csv(p,dtype=str,keep_default_na=False)
    def normmode(x): return ";".join(str(v) for v in sorted(int(k) for k in x.split(";") if k))
    expected=Counter((r.species_as_used,r.family_as_used,normmode(r.modes)) for r in t.itertuples())
    result={"normalized_csv_sha256":CSV_HASH,"normalized_rows":len(t),"expected_historical_workbook_sha256":WORKBOOK_HASH}
    try:
        data,url,ctype=request(SOURCES["nunes2021"][0])
        result.update(source_url=url,content_type=ctype,bytes=len(data),sha256=hashlib.sha256(data).hexdigest())
        w=load_workbook(io.BytesIO(data),read_only=True,data_only=True)
        result["sheets"]=w.sheetnames
        s=w["Table S1"]
        it=s.iter_rows(values_only=True)
        next(it)
        hdr=next(it)
        assert tuple(hdr[:3])==("Group","Family","Species")
        cols={}
        for i,v in enumerate(hdr):
            if str(v).strip().isdigit() and 1<=int(str(v).strip())<=74:
                k=int(str(v).strip())
                assert k not in cols
                cols[k]=i
        assert len(cols)==74
        actual=Counter(); unusual=Counter()
        for row in it:
            if str(row[0] or "").strip().lower()!="anura":continue
            f,n=str(row[1] or "").strip(),str(row[2] or "").strip()
            if not f or not n:continue
            modes=[]
            for k,i in sorted(cols.items()):
                v=str(row[i] if i<len(row) and row[i] is not None else "").strip()
                if v in {"1","1.0"}:modes.append(k)
                elif v not in {"","0","0.0"}:unusual[v]+=1
            actual[(n,f,";".join(map(str,modes)))]+=1
        w.close()
        result.update(workbook_rows=sum(actual.values()),unusual_markers=dict(unusual),
           byte_identical=result["sha256"]==WORKBOOK_HASH,
           rows_match=actual==expected,only_in_workbook=sum((actual-expected).values()),
           only_in_normalized=sum((expected-actual).values()),
           workbook_rhombophryne=[{"species":k[0],"family":k[1],"modes":k[2],"rows":v}
                                 for k,v in sorted(actual.items()) if k[0].startswith("Rhombophryne ")])
        result["status"]="reconciled" if result["byte_identical"] and result["rows_match"] else "source_discrepancy_requires_review"
    except Exception as exc:
        result.update(status="raw_source_unverified",error=repr(exc))
    return result

def diagnostic(scale,t,M,d):
    g,A,_=matrix(t,d,scale)
    orig_b=t.built_n.to_numpy()>0
    orig_n=np.asarray(A[:,orig_b].sum(1)).ravel()
    orig_eligible=orig_n>=2
    flags={"original":np.ones(len(t),bool),
           "exclude_rhombophryne":t.genus.ne("Rhombophryne").to_numpy(),
           "exclude_rhombophryne_japanese_pair":(~t.genus.eq("Rhombophryne") & ~t.species.isin(["Rhacophorus arboreus","Rhacophorus schlegelii"])).to_numpy()}
    ans={}
    for j,(label,k) in enumerate(flags.items()):
        known=np.asarray(A[:,k].sum(1)).ravel()
        coverage=known/g.all_range_species.to_numpy()
        b=k&orig_b
        n=np.asarray(A[:,b].sum(1)).ravel()
        eligible=(known>=5)&(n>=2)
        assert not (eligible&~orig_eligible).any()
        G=g.loc[eligible].reset_index(drop=True)
        X=np.ascontiguousarray(A[eligible][:,b].T.toarray(),dtype=np.int64)
        B=M[b,1:].astype(np.int64)
        T=t[b].reset_index(drop=True)
        masks={"all":np.ones(len(G),bool),"coverage50":coverage[eligible]>=.5}
        masks={m:q for m,q in masks.items() if q.any()}
        W=np.column_stack([weight(q,G.block.to_numpy()) for q in masks.values()])
        obs=((X.T@B)>0).sum(1)
        report={"excluded_known_species":int((~k).sum()),"excluded_builders":int((~k&orig_b).sum()),
                "original_eligible":int(orig_eligible.sum()),"eligible_cells":len(G),"blocks":int(G.block.nunique()),
                "median_coverage":float(np.median(coverage[eligible])),
                "observed":dict(zip(masks,(obs@W).tolist())),"references":{}}
        for i,parent in enumerate(("budget_fixed","genus_budget_fixed")):
            ss=groups(T,SCHEMES[parent])
            actual=[z for q in ss for z in subgroup(q,T.dominant_region.to_numpy())]
            base=(1-product(X,B,ss)).sum(1)@W
            real=(1-product(X,B,actual)).sum(1)@W
            vals,var,actual_var,n_split=conditional_reference(X,B,T,ss,"dominant_region",W,actual,SEED+100*scale+10*j+i)
            ref={"actual_variable_species":int(actual_var),"random_variable_species_mean":float(var.mean()),
                 "nontrivially_split_variable_strata":int(n_split),"subsets":{}}
            for u,m in enumerate(masks):
                v=vals[:,u]; o=(obs@W)[u]
                ref["subsets"][m]={"cells":int(masks[m].sum()),"blocks":int(G.loc[masks[m],"block"].nunique()),
                   "observed":float(o),"parent_expected":float(base[u]),"geography_expected":float(real[u]),
                   "random_mean":float(v.mean()),"random_sd":float(v.std(ddof=1)),
                   "actual_minus_random":float(real[u]-v.mean()),
                   "lower_reference_tail":float((1+sum(v<=real[u]+1e-12))/(N+1))}
            report["references"][parent]=ref
            pd.DataFrame(vals,columns=list(masks)).assign(variable_species=var).to_csv(OUT/f"{label}_{parent}_{scale}_draws.csv",index=False)
        ans[label]=report
        print("FINISHED",scale,label,flush=True)
    return ans

def main():
    selftest()
    OUT.mkdir(parents=True,exist_ok=True)
    audit=raw_audit()
    (OUT/"raw_source_audit.json").write_text(json.dumps(audit,indent=2,allow_nan=False)+"\n")
    t,M,d=get_frame()
    result={"status":"historical_trait_uncertainty_sensitivity_not_validation",
       "raw_source_audit_status":audit["status"],
       "primary":"200 km family-budget geographic diagnostic after removing Rhombophryne source-coded traits as unknown, recalculating eligibility and coverage; same-size partition reference",
       "n_random_partitions":N,"seed":SEED,"scales":{}}
    for scale in (200,100):result["scales"][str(scale)]=diagnostic(scale,t,M,d)
    result["limits"]=["Raw source reconciliation is separate from direct biological evidence.",
      "Exclusions are post hoc literature-motivated sensitivity; not comprehensive evidence review.",
      "Historical species names may be synonyms, not verified modern taxa.",
      "Excluded species remain in total range richness denominator, not reclassified as non-builders.",
      "Changed eligible frames may contribute to sensitivity; no independent replication or recipient inference."]
    (OUT/"summary.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("EVIDENCE_AUDIT_RESULT",json.dumps(result,allow_nan=False),flush=True)
if __name__=="__main__":main()
