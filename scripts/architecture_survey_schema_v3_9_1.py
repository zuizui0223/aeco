#!/usr/bin/env python3
"""Recover hash-pinned survey and reproductive traits; explicit workbook schema."""
import hashlib,json,re
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
import architecture_survey_validation_v3_9 as prior

OUT=Path("results/v3.9.1")
SILVA="https://zenodo.org/api/records/4979053/files/Data%20amphibian.xls/content"
ZAMUDIO="https://zenodo.org/api/records/5024246/files/Zamudioetal_FrogReproductionDataset_AmNat.xlsx/content"
def recover(url,sha):
    raw,meta=prior.fetch(url)
    assert prior.sha(raw)==sha, (url,meta)
    return prior.workbook(raw,url),meta
def parse(sheets):
    d=sheets["Plan1"]
    assert d.shape==(269,29)
    h=d.iloc[0].map(prior.norm).tolist()
    assert h[:2]==["Espécie","MR"] and len(set(h[2:]))==27 and all(h[2:])
    names=d.iloc[1:,0].map(prior.norm).tolist()
    assert all(names) and len(set(names))==268
    v=d.iloc[1:,2:].apply(lambda col:col.map(prior.binary))
    assert v.notna().all().all(),"non-explicit binary entries"
    A=v.to_numpy(dtype=int)
    assert (A.sum(1)>0).all() and (A.sum(0)>0).all()
    return "Plan1",False,names,h[2:],A

# Conservative foam-only crosswalk of Silva 2012 Table 1; codes not
# indicating foam do NOT establish absence of other construction.
FOAM={11:"foam_floating",12:"foam_floating",13:"foam_depression",
      14:"foam_container",28:"foam_ground",30:"foam_burrow",32:"foam_burrow"}
def foam_label(x):
    # Accept only explicit mode IDs, single or multiple; do not guess uncertain text.
    s=prior.norm(x).lower()
    if not re.fullmatch(r"mode\s*\d+(?:\s*(?:,|;|/|and|e|\+)\s*(?:mode\s*)?\d+)*",s):
        return None
    codes={int(q) for q in re.findall(r"\d+",s)}
    if not codes<=set(range(1,40)):return None
    return tuple(sorted({FOAM[k] for k in codes if k in FOAM}))
def foam_test(sheets):
    _,_,names,_,A=parse(sheets)
    raw=sheets["Plan1"].iloc[1:,1].tolist()
    src=[foam_label(x) for x in raw]
    t,labels=prior.load_traits();t=t.set_index("species")
    known=np.array([s in t.index for s in names])
    audit=[];ix=[]
    for i,s in enumerate(names):
        if src[i] is None:continue
        hist=tuple(sorted(x for x in t.loc[s,"portfolio"] if x.startswith("foam_"))) if known[i] else None
        if known[i]:
            audit.append({"species":s,"source_mode":prior.norm(raw[i]),"source_foam":";".join(src[i]),"historical_foam":";".join(hist),
              "agreement":"exact" if hist==src[i] else ("overlap" if set(hist)&set(src[i]) else "different")})
            if src[i]:ix.append(i)
    pd.DataFrame(audit).to_csv(OUT/"silva_foam_concordance.csv",index=False)
    result={"raw_mode_counts":dict(Counter(prior.norm(x) for x in raw)),
       "unparsed_mode_rows":sum(x is None for x in src),"source_foam_species":sum(bool(x) for x in src),
       "source_foam_with_exact_family_join":len(ix),"concordance":dict(Counter(a["agreement"] for a in audit))}
    if not ix:return dict(result,status="no_supported_foam_taxa")
    X=A[ix];B=np.array([[int(k in src[i]) for k in sorted(set(FOAM.values()))] for i in ix],int)
    T=t.loc[[names[i] for i in ix]].copy()
    T["prevalence_bin"]=np.floor(np.log2(X.sum(1))).astype(int);T["foam_budget"]=B.sum(1)
    groups=[np.asarray(q) for q in T.groupby(["family_as_used","prevalence_bin","foam_budget"],sort=True).indices.values()]
    var=[q for q in groups if len(np.unique(B[q],axis=0))>1]
    movable=np.concatenate(var) if var else np.array([],int)
    # Same known-richness and builder thresholds as primary, but foam-only builders.
    elig=(A[known].sum(0)>=5)&(X.sum(0)>=2)
    m=int(elig.sum())
    if m==0:return dict(result,status="no_eligible_sites")
    obs=((X.T@B)>0).sum(1);rng=np.random.default_rng(20261210)
    v=np.empty(prior.N)
    for j in range(prior.N):
        p=np.arange(len(T))
        for q in var:p[q]=rng.permutation(q)
        assert np.array_equal(B.sum(1),B[p].sum(1))
        v[j]=((X.T@B[p])>0).sum(1)[elig].mean()
    o=float(obs[elig].mean());support=m>=10 and len(var)>=2 and len(movable)>=10 and int((elig&(X[movable].sum(0)>0)).sum())>=5 and v.std()>1e-12
    result.update(status="eligible" if support else "limited_support_descriptive_only",eligible_sites=m,
       variable_strata=len(var),variable_species=len(movable),observed=o,expected=float(v.mean()),delta=float(o-v.mean()),
       lower_tail=float((1+sum(v<=o+1e-12))/(len(v)+1)),null_sd=float(v.std(ddof=1)))
    pd.DataFrame({"all":v}).to_csv(OUT/"silva_source_foam_draws.csv",index=False)
    return result

def zamudio(sheets):
    d=sheets["DATASET"]
    assert d.shape==(334,14)
    h=d.iloc[3].map(prior.norm).tolist()
    assert h[:2]==["Species","Family"] and "Egg placement" in h and "Hidden amplexus" in h
    d=d.iloc[4:].copy();d.columns=h
    names=d.Species.map(prior.norm);assert names.is_unique and names.ne("").all() and len(names)==330
    # Table 1 labels, with explicit common spelling variants only. Unrecognized
    # strings remain unmapped. No analysis of the paper's own mating hypotheses.
    mapping={"aquatic":0,"directly in water":0,"aquatic nest":1,"aquatic with nest":1,
       "aquatic, with nest":1,"aquatic (nest)":1,"terrestrial without nest":0,
       "terrestrial, without nest":0,"terrestrial (no nest)":0,"terrestrial no nest":0,
       "terrestrial with nest":1,"terrestrial, with nest":1,"terrestrial nest":1,
       "terrestrial (nest)":1}
    t,_=prior.load_traits();t=t.set_index("species")
    rows=[];counts=Counter()
    for name,egg,family in zip(names,d["Egg placement"],d.Family):
        k=prior.norm(egg).lower()
        counts[k]+=1
        if name not in t.index or k not in mapping:continue
        p=t.loc[name,"portfolio"];b=int(t.loc[name,"built_n"]>0)
        # Historical no-documented category is not a verified absence.
        rows.append({"species":name,"family_2016":prior.norm(family),"egg_placement_2016":k,
            "constructed_2016":mapping[k],"historical_categories":";".join(p),"historical_any":b,
            "agreement":"same_status" if b==mapping[k] else "review_disagreement"})
    pd.DataFrame(rows).to_csv(OUT/"zamudio_construction_concordance.csv",index=False)
    return {"source_rows":330,"egg_placement_raw_counts":dict(counts),
      "recognized_nonmissing_rows":sum(v for k,v in counts.items() if k in mapping),
      "unmapped_nonmissing_labels":{k:v for k,v in counts.items() if k and k not in mapping},
      "comparable_exact_name_rows":len(rows),"status_counts":dict(Counter(x["agreement"] for x in rows)),
      "scope":"Broad most-common oviposition construction vs historical any documented architecture; not exact structural category or direct-observation validation."}

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    result={"status":"source_pinned_schema_replay","survey":{"status":"not_run"}}
    for key,url,h,fn in [("silva",SILVA,"e30b47784fcb865a5386f394f33e4fbccd66c7bf7b011f094b5e6cd5cd9949e1",None),
       ("zamudio",ZAMUDIO,"6db4a2641a619c04769771647c4ec590ab1c0ec1cbf3cf0c631a017be55395bf",zamudio)]:
        try:
            sheets,meta=recover(url,h);result[key+"_provenance"]=meta
            if key=="silva":
                _,_,names,_,A=parse(sheets)
                bad=[s for s in names if not prior.BINOM.fullmatch(s)]
                result["parser_audit"]={"rows":len(names),"columns":A.shape[1],"non_binomial_labels":bad,
                   "old_regex_eligible":len(names)-len(bad),"explicit_binary":True}
                prior.parse_matrix=parse
                prior.OUT=OUT
                result["survey"]=prior.analyze(sheets)
                result["source_foam"]=foam_test(sheets)
            else:result["zamudio"]=fn(sheets)
        except Exception as e:result[key+"_error"]=repr(e)
    (OUT/"summary.json").write_text(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False)+"\n")
    print("SCHEMA_REPLAY_RESULT",json.dumps(result,ensure_ascii=False,allow_nan=False),flush=True)
if __name__=="__main__":main()
