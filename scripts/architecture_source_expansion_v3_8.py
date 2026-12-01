#!/usr/bin/env python3
"""V3.8 add source-coded 2015 traits absent from the 2021 table.
Same range data and existing cells; independent compilation, not independent field data."""
import hashlib,json
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from builder_redundancy_v3_2 import get_frame,matrix,SCHEMES,LABELS,TR
from architecture_geographic_pools_v3_3 import product,groups,weight,selftest
from architecture_pool_attribution_v3_4 import conditional_reference,subgroup

OUT=Path("results/v3.8")
SEED=20261208
MAP={"0":"foam_floating","1":"foam_depression","2":"foam_burrow","3":"foam_burrow"}
def read_checked(p,h):
    raw=Path(p).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==h,p
    return raw

def source_audit(t,d):
    import io
    raw=read_checked("scratch/v37/springer_m4_tables.json","1e1b9a9fe86dcb40058969ca7fd332688397da48cfdb18fce76fcf7ba5c3ecfa")
    rows=json.loads(raw)[0]
    assert len(rows)==37 and rows[0][0]=="Species" and "Reproductive" in rows[0][1]
    n=pd.read_csv(io.BytesIO(read_checked("scratch/v3.0_traits/nunes2021_traits.csv","dbf2eff9d9f4a476dcaef3c1a5c2f00e05859a93b14e582cde9e26630af0af43")),dtype=str,keep_default_na=False)
    n=n.loc[~n.species_as_used.duplicated(keep=False)].set_index("species_as_used")
    cross=json.loads(Path("scratch/v31/architecture_crosswalk.json").read_text())
    mode_map={int(m):k for k,v in cross["categories"].items() for m in v}
    names=set(d.species); old=set(t.species)
    out=[]
    for r in rows[2:]:
        assert len(r)==13,r
        name=" ".join(r[0].split())
        s={"Adenomera sac i":"Adenomera saci"}.get(name,name)
        state=r[1].strip()
        assert state in {*MAP,"?"}
        cat=MAP.get(state)
        cats=set()
        if s in n.index:
            cats={mode_map.get(int(m),"no_documented_external_construction") for m in n.loc[s,"modes"].split(";")}
        status="unknown_2015" if cat is None else ("candidate_new" if s not in n.index else ("exact" if cats=={cat} else ("compatible_multiple" if cat in cats else "conflict")))
        out.append(dict(raw_species=name,species=s,state_2015=state,reference_2015=r[2],
            category_2015=cat,source_2021_categories=";".join(sorted(cats)),status=status,
            exact_range_name=s in names,old_range_join=s in old))
    a=pd.DataFrame(out)
    assert a.species.is_unique and len(a)==35
    assert Counter(a.status)=={"exact":15,"compatible_multiple":1,"candidate_new":12,"unknown_2015":7}
    a.to_csv(OUT/"source_concordance.csv",index=False)
    new=a[(a.status=="candidate_new")&a.exact_range_name].copy()
    assert not set(new.species)&old
    # Preserve all prior portfolios; do not overwrite the compatible multiple-mode record.
    r=d[d.species.isin(new.species)].copy()
    if len(new):
        r["region"]=(np.floor((r.x+180)/60).astype(int).astype(str)+"_"+np.floor((r.y+90)/30).astype(int).astype(str))
        dom=(r.groupby(["species","region"]).size().rename("n").reset_index()
             .sort_values(["species","n","region"],ascending=[True,False,True])
             .drop_duplicates("species").set_index("species").region)
        new["dominant_region"]=new.species.map(dom)
        new["range_native_n"]=new.species.map(r.groupby("species").size())
        new["range_bin"]=np.floor(np.log10(new.range_native_n)).astype(int)
        new["family_as_used"]="Leptodactylidae"
        new["genus"]=new.species.str.split().str[0]
        new["built_n"]=1;new["total_n"]=1
        assert new.dominant_region.notna().all()
    new.to_csv(OUT/"new_range_matched_species.csv",index=False)
    return a,new

def new_occupancy(g,d,new,scale):
    if len(new)==0:return csr_matrix((len(g),0),dtype=int)
    q=d[d.species.isin(new.species)].copy()
    x,y=TR.transform(q.x.to_numpy(),q.y.to_numpy())
    q["ix"]=np.floor(x/(scale*1000)).astype(int);q["iy"]=np.floor(y/(scale*1000)).astype(int)
    q=q[["species","ix","iy"]].drop_duplicates()
    cells=g[["ix","iy"]].assign(gi=np.arange(len(g)))
    q=q.merge(cells,on=["ix","iy"],validate="many_to_one").merge(new[["species"]].assign(si=np.arange(len(new))),on="species",validate="many_to_one")
    return csr_matrix((np.ones(len(q),dtype=int),(q.gi,q.si)),shape=(len(g),len(new)))

def run(scale,t,M,d,new):
    g,A,_=matrix(t,d,scale)
    old_builder=t.built_n.to_numpy()>0
    # Conservative pre-existing 31-species uncertainty exclusion.
    known=(~t.genus.eq("Rhombophryne")&~t.species.isin(["Rhacophorus arboreus","Rhacophorus schlegelii"])).to_numpy()
    b=known&old_builder
    n_known=np.asarray(A[:,known].sum(1)).ravel()
    n_builder=np.asarray(A[:,b].sum(1)).ravel()
    keep=(n_known>=5)&(n_builder>=2)
    G=g.loc[keep].reset_index(drop=True)
    X=A[keep][:,b]
    T=t[b].reset_index(drop=True).copy()
    B=M[b,1:].astype(np.int64)
    Y=new_occupancy(G,d,new,scale)
    added=np.asarray(Y.sum(1)).ravel()
    # Hold coverage selection fixed to the original, uncertainty-excluded frame.
    masks={"all":np.ones(len(G),bool),"coverage50":n_known[keep]/G.all_range_species.to_numpy()>=.5}
    W=np.column_stack([weight(m,G.block.to_numpy()) for m in masks.values()])
    assert (n_known[keep]+added<=G.all_range_species.to_numpy()).all()
    from scipy.sparse import hstack
    C=np.array([[int(x==k) for k in LABELS[1:]] for x in new.category_2015],dtype=int).reshape(len(new),len(LABELS)-1)
    assert (C.sum(1)==1).all()
    result={"cells":len(G),"blocks":int(G.block.nunique()),
            "cells_with_added_species":int((added>0).sum()),"blocks_with_added_species":int(G.loc[added>0,"block"].nunique()),
            "n_new_species_in_common_frame":int((np.asarray(Y.sum(0)).ravel()>0).sum()),"cases":{}}
    for i,(case,TX,BX,AX) in enumerate([("original",T,B,X),("expanded",pd.concat([T,new],ignore_index=True),np.vstack([B,C]),hstack([X,Y],format="csr"))]):
        XX=np.ascontiguousarray(AX.T.toarray(),dtype=np.int64)
        obs=((XX.T@BX)>0).sum(1)@W
        parent=groups(TX,SCHEMES["budget_fixed"])
        actual=[z for q in parent for z in subgroup(q,TX.dominant_region.to_numpy())]
        base=(1-product(XX,BX,parent)).sum(1)@W
        geo=(1-product(XX,BX,actual)).sum(1)@W
        v,var,var_real,split=conditional_reference(XX,BX,TX,parent,"dominant_region",W,actual,SEED+scale*10+i)
        # conditional_reference has N=499 fixed in V3.4; use actual draw count.
        out={"variable_species":int(var_real),"split_variable_strata":int(split),"subsets":{}}
        for j,m in enumerate(masks):
            a=v[:,j]
            out["subsets"][m]={"observed":float(obs[j]),"parent_expected":float(base[j]),
                "geo_expected":float(geo[j]),"actual_minus_random":float(geo[j]-a.mean()),
                "reference_mean":float(a.mean()),"reference_sd":float(a.std(ddof=1)),
                "lower_reference_tail":float((1+sum(a<=geo[j]+1e-12))/(len(a)+1))}
        result["cases"][case]=out
        pd.DataFrame(v,columns=list(masks)).assign(variable_species=var).to_csv(OUT/f"{case}_{scale}_draws.csv",index=False)
    return result

def main():
    selftest();OUT.mkdir(parents=True,exist_ok=True)
    t,M,d=get_frame()
    a,new=source_audit(t,d)
    result={"status":"cross_compilation_expansion_sensitivity",
      "concordance_counts":a.status.value_counts().to_dict(),
      "new_candidates":a.loc[a.status=="candidate_new","species"].tolist(),
      "exact_range_matched_new_species":new.species.tolist(),
      "unmatched_new_candidates":a.loc[(a.status=="candidate_new")&~a.exact_range_name,"species"].tolist(),
      "primary":"200 km common uncertainty-excluded eligible frame, original vs added 2015 exact-name records, family-budget geographical refinement, same-size random reference",
      "limits":["Same historical occupancy; all additions from one family, not independent field validation.",
      "No automatic synonym joins or overwrites of existing categories; source-unknown remains unknown.",
      "Common frame excludes newly eligible cells; no inferred realized architecture abundance.",
      "Subgroup size matching does not control phylogeny; no claim of within-lineage geography."],"scales":{}}
    for scale in (200,100):result["scales"][str(scale)]=run(scale,t,M,d,new)
    (OUT/"summary.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("SOURCE_EXPANSION_RESULT",json.dumps(result,allow_nan=False),flush=True)
if __name__=="__main__":main()
