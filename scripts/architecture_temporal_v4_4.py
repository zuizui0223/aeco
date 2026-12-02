#!/usr/bin/env python3
"""V4.4: paired recorded-assemblage turnover and source schema audit.
Never infer actual nest persistence or biological absences from detections."""
import hashlib,io,json,re,math,csv
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
import architecture_survey_validation_v3_9 as base
import architecture_survey_schema_v3_9_1 as silva

OUT=Path("results/v4.4")
N=4999
SEED=20261215
PLOS="https://journals.plos.org/plosone/article/file?type=supplementary&id=10.1371/journal.pone.0214316.s003"
SHA="0aa925decb579bc523a6a33f52b43b3d74b7e54e80a29d5bd943b949d3231860"
BIO={
341:("c1b81f869affcc6af9410a2686cdae46163e77b996a7984268f397c881033bc9",1841),
403:("b7d638d5864319ccbee9b9f20384b53383ad05d0d3ac41506102567d578697a9",276),
663:("8fc4cbe73ecc06a1974ca90ef4612a5f5231b9c4b672cf840061736559d35173",530),
693:("8521164fc867e0ce04ff2b61a11ca99772c8d921e7bb56c70e7212e7ea621d33",326615)}
# Source abbreviations transcribed from Lima 2019 Fig 7 p.14, expanded with
# article text / regional checklist and ASW nomenclature; see protocol.
# No generic same-epithet or fuzzy matching.
ROWS=[
("r.rubescens","Rhinella rubescens","Bufonidae"),
("vitreoranasp.","Vitreorana sp.","Centrolenidae"),
("t.megatympanum","Thoropa megatympanum","Cycloramphidae"),
("a.flavopicta","Ameerega flavopicta","Dendrobatidae"),
("b.alvarengai","Bokermannohyla alvarengai","Hylidae"),
("b.nanuzae","Bokermannohyla nanuzae","Hylidae"),
("b.saxicola","Bokermannohyla saxicola","Hylidae"),
("d.minutus","Dendropsophus minutus","Hylidae"),
("b.albopunctata","Boana albopunctata","Hylidae"),
("b.cipoensis","Boana cipoensis","Hylidae"),
("b.lundii","Boana lundii","Hylidae"),
("s.curicica","Scinax curicica","Hylidae"),
("o.machadoi","Ololygon machadoi","Hylidae"),
("s.squalirostris","Scinax squalirostris","Hylidae"),
("t.typhonius","Trachycephalus typhonius","Hylidae"),
("p.cuvieri","Physalaemus cuvieri","Leptodactylidae"),
("p.deimaticus","Physalaemus deimaticus","Leptodactylidae"),
("p.evangelistae","Physalaemus evangelistai","Leptodactylidae"),
("p.mineira","Pseudopaludicola mineira","Leptodactylidae"),
("adenomerasp.","Adenomera sp.","Leptodactylidae"),
("l.camaquara","Leptodactylus camaquara","Leptodactylidae"),
("l.cunicularius","Leptodactylus cunicularius","Leptodactylidae"),
("l.furnarius","Leptodactylus furnarius","Leptodactylidae"),
("l.fuscus","Leptodactylus fuscus","Leptodactylidae"),
("l.jolyi","Leptodactylus jolyi","Leptodactylidae"),
("l.labyrinthicus","Leptodactylus labyrinthicus","Leptodactylidae"),
("l.latrans","Leptodactylus latrans","Leptodactylidae"),
("l.syphax","Leptodactylus syphax","Leptodactylidae"),
("o.juquinha","Odontophrynus juquinha","Odontophrynidae"),
("p.cururu","Proceratophrys cururu","Odontophrynidae"),
("p.jandaia","Phasmahyla jandaia","Phyllomedusidae"),
("p.megacephalus","Pithecopus megacephalus","Phyllomedusidae")]
# Explicit ASW-supported synonym: source Ololygon -> historical Scinax.
ALIASES={"Ololygon machadoi":"Scinax machadoi"}
def sha(x):return hashlib.sha256(x).hexdigest()
def norm(x):return re.sub(r"\s+","",base.norm(x).casefold())
def read_s3():
    raw,meta=base.fetch(PLOS,max_bytes=10000000)
    assert sha(raw)==SHA
    d=base.workbook(raw,"S3.xlsx")["Plan3"]
    assert d.shape==(36,33)
    assert base.norm(d.iat[3,0])=="Species"
    assert [base.norm(d.iat[1,2*j+1]) for j in range(16)]==[f"Stream {j}" for j in range(1,17)]
    assert [base.norm(x) for x in d.iloc[2,1:]]==["1998-1999","2015-2016"]*16
    mapping={k:(s,f) for k,s,f in ROWS}
    # Published text uses evangelistae; accepted spelling verified by ASW.
    mapping["p.evangelistai"]=mapping["p.evangelistae"]
    # Explicit spellings in the immutable S3 workbook; source article/ASW checked.
    mapping["b.albopunctatus"]=mapping["b.albopunctata"]
    mapping["p.megacephala"]=mapping["p.megacephalus"]
    keys=[norm(x) for x in d.iloc[4:,0]]
    # Also accept exact full source names, never approximate.
    for _,s,f in ROWS:mapping[norm(s)]=(s,f)
    unresolved=sorted(set(keys)-set(mapping))
    if unresolved:raise ValueError(("unmapped published labels",unresolved))
    taxa=[mapping[k][0] for k in keys];families=[mapping[k][1] for k in keys]
    assert len(set(taxa))==32 and set(taxa)=={s for _,s,_ in ROWS}
    C=np.zeros((32,16,2,2),dtype=int)
    for i in range(32):
        for j in range(32):
            s=base.norm(d.iat[i+4,j+1])
            m=re.fullmatch(r"(\d+)\s*/\s*(\d+)",s)
            assert m,("non-explicit adult/tadpole counts",i,j)
            C[i,j//2,j%2]=list(map(int,m.groups()))
    assert (C.sum((1,2,3))>0).all()
    return taxa,families,C,{"sha256":SHA,"rows":32,"streams":16,"periods":["1998-1999","2015-2016"]}

def portfolios(taxa,families):
    t,cats=base.load_traits();t=t.set_index("species")
    hist={};audit=[]
    for n,f in zip(taxa,families):
        candidates=[n]+([ALIASES[n]] if n in ALIASES else [])
        k=[x for x in candidates if x in t.index and t.loc[x,"family_as_used"]==f]
        if k and all(t.loc[x,"portfolio"]==t.loc[k[0],"portfolio"] for x in k):
            hist[n]=t.loc[k[0],"portfolio"]
            audit.append({"species":n,"historical_match":k[0],"portfolio":";".join(hist[n])})
        else:audit.append({"species":n,"historical_match":"","portfolio":""})
    # Independent 2012 source, foam only. No unsupported inference of other
    # architecture categories from nonfoam reproductive-mode codes.
    s,_=silva.recover(silva.SILVA,"e30b47784fcb865a5386f394f33e4fbccd66c7bf7b011f094b5e6cd5cd9949e1")
    _,_,names,_,_=silva.parse(s)
    d=s["Plan1"];fmap={n:silva.foam_label(v) for n,v in zip(names,d.iloc[1:,1])}
    foam={}
    for n in taxa:
        candidates=[n]+([ALIASES[n]] if n in ALIASES else [])
        v=[fmap[x] for x in candidates if x in fmap and fmap[x] is not None]
        if v and all(x==v[0] for x in v):foam[n]=v[0]
    for a in audit:
        n=a["species"]
        a["silva_foam_match"]=n in foam
        a["silva_foam_portfolio"]=";".join(foam.get(n,()))
    pd.DataFrame(audit).to_csv(OUT/"trait_join.csv",index=False)
    return hist,cats,foam,sorted(set(silva.FOAM.values()))

def test(taxa,families,A,P,cats,key,seed,prevalence=False):
    known=np.array([n in P for n in taxa])
    names=np.array(taxa)[known];f=np.array(families)[known]
    full=[P[n] for n in names]
    B=np.array([[int(k in x) for k in cats] for x in full],dtype=int).reshape(len(full),len(cats))
    built=B.sum(1)>0
    T=pd.DataFrame({"species":names[built],"family":f[built],
           "built_n":B[built].sum(1),"total_n":[len(x) for x,b in zip(full,built) if b]})
    X=A[known][built].astype(int);B=B[built]
    nall=A.sum(0);nknown=A[known].sum(0);nb=X.sum(0)
    # Eligibility depends on known species and builders, never category identity.
    eligible=(nknown>=3).all(1)&(nb>=1).all(1)&((X[:,:,0]|X[:,:,1]).sum(0)>=2)
    # At least one changed builder record, so an unchanged list cannot manufacture
    # a temporal-stability result. Remains invariant under label permutations.
    changed=(X[:,:,0]!=X[:,:,1]).any(0)
    eligible&=changed
    result={"matched_taxa":int(known.sum()),"documented_builder_taxa":len(T),
       "eligible_streams":int(eligible.sum()),"median_period_coverage":float(np.median(nknown/np.maximum(nall,1)))}
    if not eligible.any():return dict(result,status="no_eligible_streams")
    represented=X[:,eligible].sum((1,2))>0
    X=X[represented];B=B[represented];T=T.loc[represented].reset_index(drop=True)
    cols=["family","built_n","total_n"]
    if prevalence:
        T["prevalence_bin"]=np.floor(np.log2(X.sum((1,2)))).astype(int);cols+=["prevalence_bin"]
    groups=[np.asarray(q) for q in T.groupby(cols,sort=True).indices.values()]
    var=[q for q in groups if len(np.unique(B[q],axis=0))>1]
    movable=np.concatenate(var) if var else np.array([],int)
    assignments=1
    for q in var:
        a=math.factorial(len(q))
        for v in Counter(map(tuple,B[q])).values():a//=math.factorial(v)
        assignments*=a
    touched=(X[movable,:,0]!=X[movable,:,1]).any(0)
    support=eligible.sum()>=10 and len(var)>=2 and len(movable)>=10 and (eligible&touched).sum()>=5 and assignments>=100
    def stats(b):
        u=(X[:,:,0].T@b)>0;v=(X[:,:,1].T@b)>0
        den=(u|v).sum(1);assert (den[eligible]>0).all()
        dist=(u^v).sum(1)/np.maximum(den,1)
        return np.column_stack([dist,u.sum(1),v.sum(1), (u&~v).sum(1),(v&~u).sum(1)])
    obs=stats(B);o=obs[eligible].mean(0)
    rng=np.random.default_rng(seed);draws=np.empty((N,len(o)))
    for j in range(N):
        p=np.arange(len(T))
        for q in var:p[q]=rng.permutation(q)
        assert np.array_equal(B.sum(1),B[p].sum(1))
        draws[j]=stats(B[p])[eligible].mean(0)
    labels=["jaccard_turnover","early_richness","late_richness","lost_types","gained_types"]
    result.update(status="eligible" if support and draws[:,0].std()>1e-12 else "limited_support_descriptive_only",
      variable_strata=len(var),variable_builders=len(movable),changed_streams_with_variable_builders=int((eligible&touched).sum()),
      distinct_assignments=str(assignments),metrics={})
    for j,k in enumerate(labels):
        v=draws[:,j];result["metrics"][k]={"observed":float(o[j]),"expected":float(v.mean()),
             "delta":float(o[j]-v.mean()),"sd":float(v.std(ddof=1)),
             "lower_tail":float((1+sum(v<=o[j]+1e-12))/(N+1)),
             "upper_tail":float((1+sum(v>=o[j]-1e-12))/(N+1))}
    s0=X[:,:,0]>0;s1=X[:,:,1]>0
    result["mean_builder_taxonomic_jaccard"]=float(((s0^s1).sum(0)/np.maximum((s0|s1).sum(0),1))[eligible].mean())
    pd.DataFrame(draws,columns=labels).to_csv(OUT/f"{key}_draws.csv",index=False)
    pd.DataFrame({"stream_index":np.arange(1,A.shape[1]+1),"eligible":eligible,
        "known_early":nknown[:,0],"known_late":nknown[:,1],"builders_early":nb[:,0],"builders_late":nb[:,1],
        **{k:obs[:,j] for j,k in enumerate(labels)}}).to_csv(OUT/f"{key}_streams.csv",index=False)
    return result

def bio_schema():
    out={}
    for sid,(h,n) in BIO.items():
        e={"expected_sha256":h,"page_reported_rows":n}
        try:
            raw,meta=base.fetch(f"https://biotime.st-andrews.ac.uk/dl_request.php?dl=rawdata&study={sid}",max_bytes=80000000)
            e.update(sha256=sha(raw),bytes=len(raw))
            if e["sha256"]!=h:raise ValueError("response bytes changed since V4.3.2")
            prefix=raw[:512].decode("utf-8-sig",errors="replace").lstrip().casefold()
            if prefix.startswith(("<html","<!doctype","<?xml")):
                raise ValueError("not CSV: markup response")
            parsed=[]
            for delim in (",",";","\t"):
                try:
                    d=pd.read_csv(io.BytesIO(raw),sep=delim,dtype=str,keep_default_na=False,encoding="utf-8-sig")
                    if len(d.columns)>1:parsed.append((delim,d))
                except (ValueError,UnicodeError,pd.errors.ParserError):pass
            # Use exact published row count + unique delimiter; no outcome data used.
            parsed=[(a,d) for a,d in parsed if len(d)==n]
            assert len(parsed)==1,("schema candidate count",len(parsed))
            delim,d=parsed[0]
            cols={k.strip().casefold():k for k in d.columns}
            e.update(status="schema_only",columns=list(d.columns),rows=len(d),delimiter=repr(delim))
            if len(cols)!=len(d.columns):raise ValueError("duplicate normalized columns")
            required={"study_id","year","sample_desc","valid_name"}
            e["missing_documented_fields"]=sorted(required-set(cols))
            if required<=set(cols):
                e["study_id_values"]=sorted(set(d[cols["study_id"]].str.strip()))[:20]
                y=pd.to_numeric(d[cols["year"]],errors="coerce")
                e["invalid_year_rows"]=int((y.isna()|(y!=np.floor(y))).sum())
                e["year_values"]=sorted(y.dropna().unique().tolist())[:100]
                e["sample_desc_count"]=int(d[cols["sample_desc"]].nunique())
                e["name_count"]=int(d[cols["valid_name"]].nunique())
            # Explicit schema audit only. No site IDs or raw record contents.
        except Exception as x:e.update(status="unverified",error=repr(x))
        out[str(sid)]=e
    return out

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    result={"status":"temporal_pilot","primary":"Lima standardized two-period recorded architecture Jaccard turnover, fixed historical builder/category budgets and family, lower-tail test; support-gated",
       "permutations":N,"results":{},"biotime_schema":bio_schema(),
       "limits":["Single regional resurvey; imperfect detection. No actual nest persistence or extinction inference.",
         "Abbreviations resolved only using predeclared source names and explicit synonym; unmatched taxa retained in denominators.",
         "Secondary life-stage and Silva foam-only source contrasts are not independent replications."]}
    try:
        taxa,f,C,meta=read_s3();result["source"]=meta
        hist,cats,foam,fc=portfolios(taxa,f)
        frames=[("historical_all",C.sum(3)>0,hist,cats,False),
                ("historical_prevalence",C.sum(3)>0,hist,cats,True),
                ("historical_adults",C[:,:,:,0]>0,hist,cats,False),
                ("historical_tadpoles",C[:,:,:,1]>0,hist,cats,False),
                ("silva_foam",C.sum(3)>0,foam,fc,False)]
        for i,(k,A,P,L,prev) in enumerate(frames):
            result["results"][k]=test(taxa,f,A,P,L,k,SEED+i,prev)
    except Exception as e:result["source_or_test_error"]=repr(e)
    (OUT/"summary.json").write_text(json.dumps(result,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
    print("TEMPORAL_PILOT_RESULT",json.dumps(result,ensure_ascii=False,allow_nan=False),flush=True)
if __name__=="__main__":main()
