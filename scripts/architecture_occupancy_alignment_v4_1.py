#!/usr/bin/env python3
"""V4.1: paired historical range vs observed inventory representation.
Same geographic pools, shared exact-name trait universe, identical label null.
No claim that surveyed non-detection is absence or maps are ground truth."""
import hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from builder_redundancy_v3_2 import get_frame,SCHEMES,LABELS,TR
from architecture_geographic_pools_v3_3 import product,groups,selftest
from architecture_pool_attribution_v3_4 import conditional_reference,subgroup
import architecture_observed_scale_v4_0 as v40
import architecture_coordinate_code_v4_0_1 as v401

OUT=Path("results/v4.1")
OLD=Path("scratch/v401/summary.json")
OLD_SHA="96e766c8b1279f66c71fb7a8c3f74a4bda7b4937e4c303eaa3bd0d9eedf3411c"
N=1999
SEED=20261212

def gridxy(lon,lat,scale):
    x,y=TR.transform(np.asarray(lon,dtype=float),np.asarray(lat,dtype=float))
    return np.floor(x/(scale*1000)).astype(int),np.floor(y/(scale*1000)).astype(int)

def align(site,keys,A,idx,t,M,d,scale,cap,old):
    members,refs=v40.make_grid(site,idx,scale,cap)
    assert len(members)==old["n_pools"]
    assert len(np.unique(np.concatenate(members)))==old["n_selected_sites"]
    assert len(set(np.concatenate(refs)))==old["n_distinct_references"]
    # Primary shared candidate universe: exact historical trait/range names also
    # appearing anywhere in the inventory source, with previously flagged labels withheld.
    good=t.species.isin(keys)&~t.genus.eq("Rhombophryne")&~t.species.isin(["Rhacophorus arboreus","Rhacophorus schlegelii"])
    T=t.loc[good].reset_index(drop=True)
    B=M[good]
    assert T.species.is_unique and np.array_equal(B.sum(1),T.total_n)
    key_index={k:i for i,k in enumerate(keys)}
    obs_idx=np.array([key_index[k] for k in T.species])
    S0=A[:,obs_idx]
    S=np.stack([(np.asarray(S0[q].sum(0)).ravel()>0).astype(int) for q in members])
    cell=[]
    for q in members:
        ix,iy=gridxy(site.longitude.iloc[q],site.latitude.iloc[q],scale)
        assert len(set(zip(ix,iy)))==1
        cell.append((int(ix[0]),int(iy[0])))
    assert len(set(cell))==len(cell)
    cells=pd.DataFrame(cell,columns=["ix","iy"]).assign(gi=np.arange(len(cell)))
    rr=d[d.species.isin(T.species)].copy()
    rr["ix"],rr["iy"]=gridxy(rr.x,rr.y,scale)
    rr=rr[["species","ix","iy"]].drop_duplicates().merge(cells,on=["ix","iy"],validate="many_to_one")
    rr=rr.merge(T[["species"]].assign(si=np.arange(len(T))),on="species",validate="many_to_one")
    R=csr_matrix((np.ones(len(rr),int),(rr.gi,rr.si)),shape=S.shape).toarray()
    assert R.max()<=1 and S.max()<=1
    # Compare identical species columns, but do not require cell-level overlap.
    # Never label a survey-unrecorded species absent in the biological sense.
    return T,B,R,S,members,refs

def tail(x,o):
    return float((1+sum(x<=o+1e-12))/(len(x)+1))

def report_stat(v,o):
    return {"observed":float(o),"expected":float(v.mean()),"delta":float(o-v.mean()),
            "null_sd":float(v.std(ddof=1)),"p_lower":tail(v,o),
            "p_upper":float((1+sum(v>=o-1e-12))/(len(v)+1)),
            "null_interval_95":np.quantile(v,[.025,.975]).tolist()}

def test(T,M,R,S,members,refs,key,shared_present_only,seed):
    # Optionally restrict to taxa represented in both sources somewhere in the
    # candidate cells, not necessarily the same cell; defined before any null.
    if shared_present_only:
        keep=(R.sum(0)>0)&(S.sum(0)>0)
        T=T.loc[keep].reset_index(drop=True);M=M[keep];R=R[:,keep];S=S[:,keep]
    b=T.built_n.to_numpy()>0
    cells=(R.sum(1)>=5)&(S.sum(1)>=5)&(R[:,b].sum(1)>=2)&(S[:,b].sum(1)>=2)
    nr=int(cells.sum())
    ans={"status":"not_run","candidate_pools":len(R),"retained_pools":nr,
         "shared_candidate_trait_taxa":len(T),"shared_present_only":bool(shared_present_only)}
    if nr==0:return dict(ans,status="no_common_eligible_pools")
    R,S=R[cells],S[cells]
    # Drop taxa never represented in either retained matrix. The same pool
    # is used for both representations, including taxa recorded in only one.
    represented=(R.sum(0)+S.sum(0))>0
    common=(R&S).sum(1);union=(R|S).sum(1)
    nR=R.sum(1);nS=S.sum(1)
    ans.update(represented_trait_taxa=int(represented.sum()),
       map_only_taxa=int(((R.sum(0)>0)&(S.sum(0)==0)).sum()),
       survey_only_taxa=int(((S.sum(0)>0)&(R.sum(0)==0)).sum()),
       taxa_present_in_both=int(((R.sum(0)>0)&(S.sum(0)>0)).sum()),
       median_range_known_richness=float(np.median(nR)),median_survey_known_richness=float(np.median(nS)),
       median_incidence_jaccard=float(np.median(common/union)),
       survey_species_cell_pairs_not_in_range=int((S&(1-R)).sum()),
       survey_species_cell_pairs=int(S.sum()),
       range_species_cell_pairs_not_recorded=int((R&(1-S)).sum()),
       range_species_cell_pairs=int(R.sum()))
    keep=represented&b
    T=T.loc[keep].reset_index(drop=True)
    B=M[keep,1:].astype(np.int64)
    X,Y=R[:,keep].astype(np.int64),S[:,keep].astype(np.int64)
    assert (B.sum(1)>0).all()
    assert np.array_equal(B.sum(1),T.built_n.to_numpy())
    parent=groups(T,SCHEMES["budget_fixed"])
    var=[q for q in parent if len(np.unique(B[q],axis=0))>1]
    moved=np.concatenate(var) if var else np.array([],dtype=int)
    both_touched=(X[:,moved].sum(1)>0)&(Y[:,moved].sum(1)>0)
    nrefs=len(set(np.concatenate([refs[i] for i in np.flatnonzero(cells)])))
    ans.update(builder_taxa=len(T),variable_strata=len(var),variable_builders=len(moved),
      pools_touched_in_both=int(both_touched.sum()),distinct_references=nrefs,
      selected_sites=int(sum(len(members[i]) for i in np.flatnonzero(cells))))
    support=nr>=10 and nrefs>=10 and len(var)>=2 and len(moved)>=10 and both_touched.sum()>=5
    def stats(B0):
        r=((X@B0)>0).sum(1);s=((Y@B0)>0).sum(1)
        return np.column_stack([r,s,r-s])
    obs=stats(B);o=obs.mean(0)
    rng=np.random.default_rng(seed)
    draws=np.empty((N,3));sm=np.zeros_like(obs,dtype=float)
    for i in range(N):
        p=np.arange(len(T))
        for q in var:p[q]=rng.permutation(q)
        assert np.array_equal(T.built_n.to_numpy(),T.built_n.to_numpy()[p])
        assert np.array_equal(T.total_n.to_numpy(),T.total_n.to_numpy()[p])
        z=stats(B[p]);sm+=z;draws[i]=z.mean(0)
    metrics={k:report_stat(draws[:,j],o[j]) for j,k in enumerate(("range","survey","range_minus_survey"))}
    assert abs(metrics["range_minus_survey"]["delta"]-(metrics["range"]["delta"]-metrics["survey"]["delta"]))<1e-10
    ans.update(status="eligible" if support and metrics["range_minus_survey"]["null_sd"]>1e-12 else "limited_support_descriptive_only",
        metrics=metrics,minimum_support=bool(support))
    pd.DataFrame(draws,columns=["range","survey","range_minus_survey"]).to_csv(OUT/f"{key}_draws.csv",index=False)
    pd.DataFrame({"pool_index":np.arange(1,nr+1),"range_known":nR,"survey_known":nS,"shared_known":common,
       "range_builders":X.sum(1),"survey_builders":Y.sum(1),
       "observed_range":obs[:,0],"observed_survey":obs[:,1],"observed_difference":obs[:,2],
       "expected_range":sm[:,0]/N,"expected_survey":sm[:,1]/N,"expected_difference":sm[:,2]/N}).to_csv(OUT/f"{key}_pools.csv",index=False)
    # Secondary: earlier geographic-refinement diagnostic, now on the paired matrices.
    # Equal cell weights in both halves; same randomly partitioned label strata.
    C=np.ascontiguousarray(np.concatenate([X.T,Y.T],axis=1),dtype=np.int64)
    W=np.zeros((2*nr,2));W[:nr,0]=1/nr;W[nr:,1]=1/nr
    actual=[z for q in parent for z in subgroup(q,T.dominant_region.to_numpy())]
    e=(1-product(C,B,parent)).sum(1)@W
    g=(1-product(C,B,actual)).sum(1)@W
    # Monte Carlo mean under label null should approximate exact expectation.
    for j in (0,1):
        assert abs(e[j]-draws[:,j].mean())<=6*draws[:,j].std(ddof=1)/np.sqrt(N)+1e-8
    v,var_count,var_real,split=conditional_reference(C,B,T,parent,"dominant_region",W,actual,seed+100)
    v=np.column_stack([v,v[:,0]-v[:,1]])
    e=np.r_[e,e[0]-e[1]];g=np.r_[g,g[0]-g[1]]
    geo={}
    for j,k in enumerate(("range","survey","range_minus_survey")):
        a=v[:,j]
        geo[k]={"parent_exact":float(e[j]),"geo_exact":float(g[j]),"geo_shift":float(g[j]-e[j]),
          "reference_mean":float(a.mean()),"actual_minus_random":float(g[j]-a.mean()),
          "reference_sd":float(a.std(ddof=1)),"lower_reference_tail":tail(a,g[j]),
          "status":"eligible" if support and split>=2 and var_real>=10 and a.std(ddof=1)>1e-12 else "limited_support_descriptive_only"}
    ans["geographic_diagnostic"]={"actual_variable_species":int(var_real),"random_variable_species_mean":float(var_count.mean()),
         "split_variable_strata":int(split),"metrics":geo}
    pd.DataFrame(v,columns=["range","survey","range_minus_survey"]).assign(variable_species=var_count).to_csv(OUT/f"{key}_geo_draws.csv",index=False)
    return ans

def main():
    OUT.mkdir(parents=True,exist_ok=True);selftest();v40.OUT=OUT
    raw=OLD.read_bytes();assert hashlib.sha256(raw).hexdigest()==OLD_SHA
    old=json.loads(raw)
    data,meta=v40.acquire()
    assert meta["sha256"]==old["source"]["sha256"] and meta["member_sha256"]==old["source"]["member_sha256"]
    site,keys,A,legacy,_,_,audit=v40.frame(data)
    assert audit==old["audit"]
    site=site.copy();site["coordinate_precision"]=site.coordinate_precision.str.strip().str.lower().replace({"gms":"dms"})
    idx,_=v401.eligible(site,keys,A,legacy)
    assert len(idx)==558
    t,M,d=get_frame()
    report={"status":"paired_occupancy_representation_followup","source":meta,
      "source_v401_summary_sha256":OLD_SHA,
      "primary":"200 km all distinct-reference sites, same inventory cells and exact common regional trait universe, paired lower-tail range-minus-survey union-richness statistic under shared budget label null",
      "n_permutations":N,"seed":SEED,"results":{},
      "limits":["Follow-up on previous results, not independent replication.",
         "gms/dms interpretation unconfirmed; site selection unchanged from V4.0.1.",
         "Range grids and inventory lists differ in spatial support, time and detectability; range-only taxa not proven absent at sites.",
         "Common taxon frame is a restriction; does not represent full global data or all surveyed species.",
         "Paired null contrasts diagnose occupancy representation; do not identify its causal effects.",
         "No nest abundance, actual coexistence, or recipient effects."]}
    for i,(scale,cap,shared) in enumerate([(200,False,False),(200,True,False),(100,True,False),(200,False,True)]):
        k=f"gms_exact_{scale}_{'3sites' if cap else 'allrefs'}"
        T,B,R,S,members,refs=align(site,keys,A,idx,t,M,d,scale,cap,old["results"][k])
        key=f"{scale}_{'3sites' if cap else 'allrefs'}_{'shared_presence' if shared else 'regional_universe'}"
        report["results"][key]=test(T,B,R,S,members,refs,key,shared,SEED+i)
        print("FINISHED",key,flush=True)
    (OUT/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("OCCUPANCY_ALIGNMENT_RESULT",json.dumps(report,allow_nan=False),flush=True)
if __name__=="__main__":main()
