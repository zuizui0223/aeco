#!/usr/bin/env python3
"""V4.0 paired grain comparison within the same observed-inventory dataset.
Fixed three-site pools from distinct references; identical species-label null
at site and pooled grain. No inferred nest abundance or actual co-occurrence
within one habitat at the pooled grain."""
import hashlib,io,json,re,subprocess,zipfile
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
from pyproj import Transformer
from scipy.sparse import csr_matrix
import architecture_survey_validation_v3_9 as prior

OUT=Path("results/v4.0")
REF="c5566abd64fc15089f1f024853bad9c37b4a563a"
BLOB="6fecf07712398001711a7ecc85ad8ea2d06f93d9"
URL=f"https://raw.githubusercontent.com/mauriciovancine/ATLANTIC-AMPHIBIANS/{REF}/DataS1.zip"
SEED=20261211
N=1999
BINOM=prior.BINOM

def read_csv(raw):
    # Require a unique decoded table; no heuristic column interpretation.
    for enc in ("utf-8-sig","cp1252","latin1"):
        try:text=raw.decode(enc)
        except UnicodeDecodeError:continue
        valid=[]
        for sep in (",",";","\t"):
            try:d=pd.read_csv(io.StringIO(text),sep=sep,dtype=str,keep_default_na=False)
            except (pd.errors.ParserError,UnicodeError):continue
            d.columns=[x.strip().lower() for x in d.columns]
            if len(d.columns)>1 and "id" in d.columns or "reference_number" in d.columns and len(d.columns)>1:
                valid.append(d)
        if len(valid)==1:return valid[0]
        if len(valid)>1:raise ValueError("ambiguous CSV delimiters")
    raise ValueError("unrecognized CSV schema")

def acquire():
    raw,meta=prior.fetch(URL)
    sha=hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()
    assert sha==BLOB,(sha,meta)
    p=OUT/"source_archive.tmp"
    p.write_bytes(raw)
    try:
        # Author's .zip file has a RAR4 signature. Confirm actual signature and
        # extract named CSV members without expanding an untrusted directory.
        if raw.startswith(b"Rar!\x1a\x07\x00"):
            archive_type="rar4"
            names=subprocess.check_output(["bsdtar","-tf",str(p)],text=True).splitlines()
            def member(name):return subprocess.check_output(["bsdtar","-xOf",str(p),name])
        elif zipfile.is_zipfile(io.BytesIO(raw)):
            archive_type="zip";z=zipfile.ZipFile(io.BytesIO(raw));names=z.namelist()
            def member(name):return z.read(name)
        else:raise ValueError("unknown archive signature")
        data={};hashes={}
        for k in ("species","sites","references"):
            q=[n for n in names if Path(n).name.lower()==f"atlantic_amphibians_{k}.csv"]
            assert len(q)==1,(k,names)
            b=member(q[0]);hashes[k]=prior.sha(b);data[k]=read_csv(b)
        return data,dict(meta,source_ref=REF,git_blob_sha1=sha,archive_type=archive_type,
                         member_sha256=hashes,schemas={k:{"rows":len(v),"columns":list(v.columns)} for k,v in data.items()})
    finally:p.unlink(missing_ok=True)

def taxonomy(species):
    # Primary: author-curated accepted-name field, exact join. Unknown valid
    # names retain an original-label placeholder in the denominator.
    p=species.copy()
    p["original"]=p.species.map(prior.norm)
    p["accepted"]=p.valid_name.map(prior.norm)
    good=p.accepted.str.fullmatch(BINOM)
    assert p.loc[~good,"original"].ne("").all()
    p["key"]=p.accepted.where(good,"unresolved:"+p.original)
    t,labels=prior.load_traits();t=t.set_index("species")
    # Sensitivity: source's documented original -> accepted crosswalk, only
    # exact one-to-one mappings between name labels and compatible families.
    # Do not use fuzzy matches or assume unidentified species are known.
    a=p[good&p.original.str.fullmatch(BINOM)][["original","accepted","family"]].drop_duplicates()
    safe=a.groupby("original").accepted.nunique()
    a=a[a.original.map(safe)==1]
    rows=[]
    for dest,q in a.groupby("accepted"):
        if dest in t.index:continue
        candidates=[s for s in sorted(set(q.original)) if s in t.index]
        if not candidates:continue
        v=t.loc[candidates]
        if v.family_as_used.nunique()!=1 or v.portfolio.nunique()!=1:continue
        if set(q.family.map(prior.norm))!={v.family_as_used.iloc[0]}:continue
        rows.append((dest,candidates,v.iloc[0]))
    ext=pd.DataFrame([r[2] for r in rows],index=pd.Index([r[0] for r in rows],name="species"),columns=t.columns)
    tx=pd.concat([t,ext]);assert tx.index.is_unique
    # Reconcile cases where multiple source old names already join directly
    # but differ from the exact accepted-name trait, without overwriting.
    conflicts=[]
    for dest,q in a.groupby("accepted"):
        if dest not in t.index:continue
        for old in sorted(set(q.original)&set(t.index)):
            if t.loc[dest,"portfolio"]!=t.loc[old,"portfolio"]:
                conflicts.append({"accepted":dest,"original":old})
    pd.DataFrame([{"accepted":dest,"source_names":";".join(candidates)} for dest,candidates,_ in rows],
                 columns=["accepted","source_names"]).to_csv(OUT/"author_crosswalk_additions.csv",index=False)
    return p,t,tx,labels,{"unresolved_record_rows":int((~good).sum()),
       "author_crosswalk_additions":len(rows),"conflicting_old_accepted_traits":conflicts}

def frame(data):
    s=data["sites"].copy();p=data["species"].copy();ref=data["references"]
    assert {"id","reference_number","longitude","latitude","coordinate_precision"}<=set(s)
    assert {"id","order","family","species","valid_name"}<=set(p)
    assert {"reference_number"}<=set(ref)
    assert len(s)==1163 and len(p)==17619 and len(ref)==389
    assert s.id.is_unique and s.id.ne("").all() and set(p.id)<=set(s.id)
    assert ref.reference_number.is_unique and set(s.reference_number)<=set(ref.reference_number)
    p=p[p.order.str.strip().eq("Anura")].copy()
    assert len(p)>0
    p,t,tx,labels,audit=taxonomy(p)
    obs=p[["id","key"]].drop_duplicates()
    audit.update(anuran_record_rows=len(p),unique_site_taxon_pairs=len(obs),
      n_taxon_keys=obs.key.nunique(),n_sites_with_anura=obs.id.nunique(),
      coordinate_precision_counts=s.coordinate_precision.value_counts().to_dict())
    keys=sorted(obs.key.unique());site=s[s.id.isin(obs.id)].sort_values("id").reset_index(drop=True)
    si={x:i for i,x in enumerate(site.id)};ki={x:i for i,x in enumerate(keys)}
    A=csr_matrix((np.ones(len(obs),int),(obs.id.map(si),obs.key.map(ki))),shape=(len(site),len(keys)))
    assert np.array_equal(np.asarray(A.sum(1)).ravel(),site.id.map(obs.groupby("id").size()).to_numpy())
    return site,keys,A,t,tx,labels,audit

def make_grid(site,idx,scale,cap):
    # Use only non-municipality source coordinates (explicit precision labels);
    # three different references per cell to limit repeated study influence.
    q=site.iloc[idx].copy();q["row"]=idx
    tr=Transformer.from_crs(4326,6933,always_xy=True)
    x,y=tr.transform(q.longitude.astype(float).to_numpy(),q.latitude.astype(float).to_numpy())
    q["ix"]=np.floor(x/(scale*1000)).astype(int);q["iy"]=np.floor(y/(scale*1000)).astype(int)
    q["hash"]=[hashlib.sha256(f"AECO-v4:{s}".encode()).hexdigest() for s in q.id]
    members=[];nref=[]
    for _,g in q.groupby(["ix","iy"],sort=True):
        # Select at most one site per literature source by a pre-outcome hash.
        g=g.sort_values("hash").drop_duplicates("reference_number")
        if len(g)<3:continue
        if cap:g=g.iloc[:3]
        members.append(g.row.to_numpy());nref.append(g.reference_number.to_numpy())
    return members,nref

def statistic(R,members):
    local=np.array([R[q].mean() for q in members])
    return local

def run(site,keys,A,T,labels,scale,cap,frame_key,force_idx=None):
    known=np.array([x in T.index for x in keys])
    T=T.loc[np.array(keys)[known]].reset_index()
    b=T.built_n.to_numpy()>0
    B=np.array([[int(x in p) for x in labels] for p in T.loc[b,"portfolio"]],dtype=int)
    TT=T.loc[b].reset_index(drop=True)
    X=A[:,known][:,b].toarray()
    n_all=np.asarray(A.sum(1)).ravel();n_known=np.asarray(A[:,known].sum(1)).ravel()
    cov=n_known/n_all
    lat=pd.to_numeric(site.latitude,errors="coerce");lon=pd.to_numeric(site.longitude,errors="coerce")
    geo=lat.between(-90,90)&lon.between(-180,180)&site.coordinate_precision.str.strip().str.lower().isin(["dms","dd","utm"])
    eligible=(n_known>=5)&(X.sum(1)>=2)&geo.to_numpy()
    idx=np.flatnonzero(eligible) if force_idx is None else np.asarray(force_idx,dtype=int)
    assert eligible[idx].all()
    members,refs=make_grid(site,idx,scale,cap)
    base={"scale_km":scale,"three_sites_per_pool":bool(cap),"trait_frame":frame_key,
          "sites_total":len(site),"exact_trait_taxa":int(known.sum()),"builder_taxa":len(TT),
          "median_site_trait_coverage":float(np.median(cov)),"eligible_sites":len(idx),
          "n_pools":len(members)}
    if not members:return dict(base,status="no_eligible_pools")
    chosen=np.unique(np.concatenate(members))
    # Estimate observed prevalence from the same full eligible-site frame at both
    # grains. Unrepresented builders removed; labels never move to nonbuilders.
    prev=X[idx].sum(0);k=prev>0
    X=X[:,k];B=B[k];TT=TT.loc[k].reset_index(drop=True)
    TT["prevalence_bin"]=np.floor(np.log2(prev[k])).astype(int)
    cols=["family_as_used","prevalence_bin","built_n","total_n"]
    groups=[np.asarray(v) for v in TT.groupby(cols,sort=True).indices.values()]
    var=[q for q in groups if len(np.unique(B[q],axis=0))>1]
    movable=np.concatenate(var) if var else np.array([],int)
    U=np.stack([(X[q].sum(0)>0).astype(int) for q in members])
    L=np.zeros((len(members),len(site)))
    for i,q in enumerate(members):L[i,q]=1/len(q)
    def metrics(B0):
        siteR=((X@B0)>0).sum(1)
        pooledR=((U@B0)>0).sum(1)
        localR=L@siteR
        return np.column_stack([localR,pooledR,pooledR-localR])
    obs=metrics(B)
    # High coverage requires ALL selected sites in the pool at >=50%.
    masks={"all":np.ones(len(members),bool),"coverage50":np.array([(cov[q]>=.5).all() for q in members])}
    masks={k:v for k,v in masks.items() if v.any()}
    draws=np.empty((N,len(masks),3));sm=np.zeros_like(obs)
    rng=np.random.default_rng(SEED+scale+(0 if cap else 1))
    for j in range(N):
        p=np.arange(len(TT))
        for q in var:p[q]=rng.permutation(q)
        assert np.array_equal(B.sum(1),B[p].sum(1))
        z=metrics(B[p]);sm+=z
        for i,m in enumerate(masks.values()):draws[j,i]=z[m].mean(0)
    expected=sm/N
    touched=U[:,movable].sum(1)>0
    ref_count=len(set(np.concatenate(refs)))
    base.update(n_selected_sites=len(chosen),n_distinct_references=ref_count,
       n_variable_strata=len(var),n_variable_builder_species=len(movable),
       pools_with_variable_builder=int(touched.sum()),metrics={})
    for i,(mname,m) in enumerate(masks.items()):
        o=obs[m].mean(0);v=draws[:,i];e=v.mean(0)
        support=int(m.sum())>=10 and len(var)>=2 and len(movable)>=10 and int((m&touched).sum())>=5 and len(set(np.concatenate([refs[j] for j in np.flatnonzero(m)])))>=10
        out={"pools":int(m.sum()),"support_gate":bool(support)}
        for j,k in enumerate(("site_mean","pooled","pooling_gain")):
            lo=float((1+sum(v[:,j]<=o[j]+1e-12))/(N+1))
            hi=float((1+sum(v[:,j]>=o[j]-1e-12))/(N+1))
            sd=float(v[:,j].std(ddof=1))
            out[k]={"observed":float(o[j]),"expected":float(e[j]),"delta":float(o[j]-e[j]),
                    "null_sd":sd,"p_lower":lo,"p_upper":hi,
                    "status":"eligible" if support and sd>1e-12 else "limited_support_descriptive_only"}
        assert abs(out["pooling_gain"]["delta"]-(out["pooled"]["delta"]-out["site_mean"]["delta"]))<1e-10
        base["metrics"][mname]=out
    prefix=f"{frame_key}_{scale}_{'3sites' if cap else 'allrefs'}"
    df=pd.DataFrame({f"{m}_{k}":draws[:,i,j] for i,m in enumerate(masks) for j,k in enumerate(("site_mean","pooled","pooling_gain"))})
    df.to_csv(OUT/f"{prefix}_draws.csv",index=False)
    pd.DataFrame({"pool_index":np.arange(1,len(members)+1),"n_sites":[len(q) for q in members],
        "coverage50":np.array([(cov[q]>=.5).all() for q in members]),
        "variable_builder":touched,
        **{f"observed_{k}":obs[:,j] for j,k in enumerate(("site_mean","pooled","pooling_gain"))},
        **{f"expected_{k}":expected[:,j] for j,k in enumerate(("site_mean","pooled","pooling_gain"))}}).to_csv(OUT/f"{prefix}_pools.csv",index=False)
    base["status"]="completed";return base

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    data,meta=acquire()
    site,keys,A,t,tx,labels,audit=frame(data)
    report={"status":"observed_inventory_paired_grain_test","source":meta,"audit":audit,
       "primary":"200 km, exactly three sites from distinct source references per cell; identical species-level permutations, one-sided lower tail of pooled union richness minus mean local union richness; exact author-accepted names",
       "results":{},
       "limits":["Species inventories, not actually observed nests; pooled inventories are not local communities.",
         "Regional data only; 1940–2017 heterogeneous survey methods and possible overlap with Silva 2012.",
         "Exact trait joins incomplete; author-curated synonym sensitivity not modern comprehensive taxonomic audit.",
         "Same label null at both grains; a grain interaction can still reflect accumulation/survey effort and species pool, not causal environment.",
         "Fixed three references per cell limits, but does not remove, shared-study and spatial dependence. No inference about recipient species."]}
    # Freeze exact-name frame as primary. Sensitivity expands author crosswalk
    # but reuses the exact same eligible sites and hash selection.
    kn=np.array([k in t.index for k in keys]);tb=t.loc[np.array(keys)[kn]]
    nknown=np.asarray(A[:,kn].sum(1)).ravel()
    nbuild=np.asarray(A[:,kn][:,tb.built_n.to_numpy()>0].sum(1)).ravel()
    geo=(pd.to_numeric(site.latitude,errors="coerce").between(-90,90)&
         pd.to_numeric(site.longitude,errors="coerce").between(-180,180)&
         site.coordinate_precision.str.strip().str.lower().isin(["dms","dd","utm"]))
    idx=np.flatnonzero((nknown>=5)&(nbuild>=2)&geo.to_numpy())
    for scale,cap,key,T in [(200,True,"exact",t),(100,True,"exact",t),(200,False,"exact",t),(200,True,"author_alias",tx)]:
        k=f"{key}_{scale}_{'3sites' if cap else 'allrefs'}"
        report["results"][k]=run(site,keys,A,T,labels,scale,cap,key,idx)
        print("FINISHED",k,flush=True)
    (OUT/"summary.json").write_text(json.dumps(report,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
    print("OBSERVED_SCALE_RESULT",json.dumps({k:v.get("metrics") for k,v in report["results"].items()},allow_nan=False),flush=True)
if __name__=="__main__":main()
