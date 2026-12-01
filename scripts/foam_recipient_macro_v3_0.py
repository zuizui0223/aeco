#!/usr/bin/env python3
"""V3.0 biogenic habitat: documented foam-nest fly lineages; coverage-first macro pilot.
Detection records, not absences, visual effects, or reproductive outcomes."""
import argparse,hashlib,json,math,re,urllib.parse,zipfile
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd
import pyproj
from foam_temporal_v1_6 import api,facet,polygon,dump
OUT=Path("results/v3.0");OUT.mkdir(parents=True,exist_ok=True)
GUILDS={
 "Asian_Caiusa":{"family":"Calliphoridae","host_family":"Rhacophoridae","species":[["Caiusa borneoensis"],["Caiusa coomani","Phumosia coomani"],["Caiusa karrakerae"],["Caiusa kurahashii"],["Caiusa violacea","Phumosia violacea","Caiusa dubiosa"]],"evidence":"10.11646/zootaxa.3952.1.1"},
 "American_Gastrops":{"family":"Ephydridae","host_family":"Leptodactylidae","species":[["Gastrops niger","Beckeriella niger"],["Gastrops willistoni","Beckeriella willistoni"]],"evidence":"10.1017/S0952836903004138; Villa et al. 1982 Brenesia 19/20:577-589"}
}
BASE={"year":"1950,2021","hasCoordinate":"true","hasGeospatialIssue":"false","occurrenceStatus":"PRESENT"}
MIN_CASES=20;MIN_CONTROLS=20;MIN_BLOCKS=5;MAX_REC=12000;MAX_CONTROL_PER_BLOCK=16
E="froth_potentially_exposed";S="froth_sheltered"
TR=pyproj.Transformer.from_crs(4326,6933,always_xy=True)
INV=pyproj.Transformer.from_crs(6933,4326,always_xy=True)
def named_species(name,family):
    d=api("species/match",{"name":name,"rank":"SPECIES","strict":"true"})
    small={k:d.get(k) for k in ("usageKey","acceptedUsageKey","scientificName","canonicalName","rank","matchType","status","family","familyKey","confidence")}
    if d.get("matchType")!="EXACT" or d.get("rank")!="SPECIES" or d.get("family")!=family:
        return small,None
    key=int(d.get("acceptedUsageKey") or d["usageKey"])
    if d.get("status") not in {"ACCEPTED","SYNONYM","HETEROTYPIC_SYNONYM","HOMOTYPIC_SYNONYM"}:return small,None
    if d.get("acceptedUsageKey"):
        a=api("species/"+str(key),{})
        if a.get("rank")!="SPECIES" or a.get("family")!=family or a.get("taxonomicStatus")!="ACCEPTED":return small,None
        small["accepted_name"]=a.get("canonicalName")
    return small,key
def cell(lon,lat):
    x,y=TR.transform(lon,lat)
    return int(np.floor(x/200000)),int(np.floor(y/200000))
def domain(name,lon,lat):
    return 55<=lon<=155 and -20<=lat<=50 if name=="Asian_Caiusa" else -150<=lon<=-30 and -60<=lat<=40
def block(lon,lat):
    return str(int(np.floor((lon+180)/30)))+"_"+str(int(np.floor((lat+90)/20)))
def frame():
    from global_range_v1_4 import read_ranges,PROVENANCE,names
    frozen=Path("scratch/v3.0_traits/nunes2021_traits.csv")
    sha=hashlib.sha256(frozen.read_bytes()).hexdigest()
    assert sha=="dbf2eff9d9f4a476dcaef3c1a5c2f00e05859a93b14e582cde9e26630af0af43"
    t=pd.read_csv(frozen,dtype=str,keep_default_na=False)
    t["species"]=names(t.species_as_used);t=t.loc[~t.species.duplicated(keep=False)].copy()
    assert len(t)==2010 and t.trait_class.str.startswith("froth_").sum()==253
    PROVENANCE["nunes2021_frozen_normalized"]={"source_run":45580337928,"artifact_id":15006670942,"csv_sha256":sha,"original_workbook_sha256":"3ec2b6ab0d457cf6bcd4bcbabd7bf51aa2ea3f1ec898d297f1f68a46a883b964"}
    r,_=read_ranges()
    t["strict"]=t.trait_class.eq(E)&t.froth_modes.map(lambda x:bool(x) and set(map(int,x.split(";")))<=set([44,45,51,52,53,54,55]))
    r=r[r.y.between(-86,86)].copy()
    x,y=TR.transform(r.x.to_numpy(),r.y.to_numpy());r["ix"]=np.floor(x/200000).astype(int);r["iy"]=np.floor(y/200000).astype(int)
    keys=["ix","iy"]
    u=r[keys+["species"]].drop_duplicates()
    v=u.merge(t[["species","family_as_used","trait_class","strict"]],on="species",how="inner",validate="many_to_one")
    assert v.species.nunique()==1698
    z=u.groupby(keys).size().rename("all_range_frogs").to_frame().join(v.groupby(keys).size().rename("known_frogs")).fillna(0)
    z=z[z.known_frogs>=5].copy()
    for name,guild in GUILDS.items():
        a=v[v.family_as_used==guild["host_family"]]
        cols={"host_known":a,"host_strict_exposed":a[a.strict],"host_original_exposed":a[a.trait_class==E],"host_sheltered":a[a.trait_class==S]}
        for c,q in cols.items():z=z.join(q.groupby(keys).size().rename(name+"_"+c)).fillna(0)
    z=z.reset_index()
    z["lon"],z["lat"]=INV.transform((z.ix+.5)*200000,(z.iy+.5)*200000)
    z["block"]=[block(x,y) for x,y in zip(z.lon,z.lat)]
    # Native cell centers are area-weighted (climate source aggregation later).
    z["known_fraction"]=z.known_frogs/z.all_range_frogs
    z.to_csv(OUT/"frog_frame.csv",index=False)
    native=r[["x","y","ix","iy"]].drop_duplicates()
    native=native.merge(z[keys],on=keys,validate="many_to_one")
    native.to_csv(OUT/"native_climate_frame.csv",index=False)
    info={"n_frame_cells":len(z),"species":int(v.species.nunique()),"n_native_centers":len(native),"source_provenance":PROVENANCE,"domains":{}}
    for name,g in GUILDS.items():
        q=z[[domain(name,x,y) for x,y in zip(z.lon,z.lat)]]
        info["domains"][name]={"n_cells":len(q),"blocks":int(q.block.nunique()),"host_family_present":int((q[name+"_host_known"]>0).sum()),"strict_exposed_present":int((q[name+"_host_strict_exposed"]>0).sum()),"sheltered_present":int((q[name+"_host_sheltered"]>0).sum())}
    return z,info
def target_records(keys,name):
    """Retrieve all eligible records below cap. Aggregate immediately; no precise locality or identifiers saved."""
    params={**BASE,"taxonKey":keys,"limit":0}
    meta=api("occurrence/search",{**params,"facet":["basisOfRecord","country"],"facetLimit":300})
    total=int(meta["count"])
    if total>MAX_REC:return {"status":"above_cap","dated_georef_hits":total},[]
    off=0;seen=set();out=[];skipped=Counter();basis=Counter();datasets=Counter();all_cells=set()
    while off<total:
        p=api("occurrence/search",{**params,"limit":300,"offset":off})
        if int(p["count"])!=total:raise ValueError("GBIF live index changed during pagination")
        rec=p["results"]
        if not rec:raise ValueError("empty page")
        for r in rec:
            k=int(r["key"])
            if k in seen:raise ValueError("duplicate occurrence pagination key")
            seen.add(k)
            if int(r.get("speciesKey",-1)) not in keys:
                skipped["species_key_mismatch"]+=1;continue
            try:x=float(r["decimalLongitude"]);y=float(r["decimalLatitude"]);year=int(r["year"])
            except (KeyError,ValueError,TypeError):
                skipped["bad_coordinates_or_year"]+=1;continue
            if not (-180<=x<=180 and -86<=y<=86 and 1950<=year<=2021):
                skipped["out_of_bounds"]+=1;continue
            if not domain(name,x,y):
                skipped["outside_prespecified_domain"]+=1;continue
            u=r.get("coordinateUncertaintyInMeters")
            try:u=float(u) if u is not None else None
            except (TypeError,ValueError):u=None
            if u is not None and u>50000:
                skipped["uncertainty_over50km"]+=1;continue
            ix,iy=cell(x,y)
            # Source independence diagnostic, not proof that records were unassociated with hosts.
            basis[str(r.get("basisOfRecord","UNKNOWN"))]+=1
            datasets[str(r.get("datasetKey","UNKNOWN"))]+=1
            # The only persisted unit is a coarse grid aggregate.
            out.append({"ix":ix,"iy":iy,"species_key":int(r["speciesKey"]),"basis":str(r.get("basisOfRecord","UNKNOWN")),"year":year,"uncertainty_known":u is not None})
            all_cells.add((ix,iy))
        off+=len(rec)
    assert len(seen)==total
    return {"status":"retrieved","dated_georef_hits":total,"records_retained":len(out),"retained_cells":len(all_cells),"skipped":dict(skipped),"basis":dict(basis),"n_datasets":len(datasets),"top_dataset_fraction":max(datasets.values())/len(out) if out else None,"country_counts":meta.get("facets",[])},out
def prepare():
    # Source frame independently validated before use; GBIF targets then family survey background.
    f,info=frame();tax=[];summaries={};samples=[]
    for name,g in GUILDS.items():
        targets={};aliases=[]
        for species in g["species"]:
            vals=[]
            for alias in species:
                try:
                    a,k=named_species(alias,g["family"]);vals.append((a,k))
                except Exception as e:vals.append(({"error":repr(e)},None))
            keys={k for _,k in vals if k is not None}
            # Alternate combinations are not silently unioned when backbone treats as distinct.
            resolved=next(iter(keys)) if len(keys)==1 else None
            aliases.append({"original":species[0],"aliases":species,"matches":[a for a,_ in vals],"candidate_keys":sorted(keys),"resolved_key":resolved})
            if resolved is not None:
                if resolved in targets:raise ValueError("distinct focal species collapse to same key")
                targets[resolved]=species[0]
        fam=api("species/match",{"name":g["family"],"rank":"FAMILY","strict":"true"})
        assert fam.get("matchType")=="EXACT" and fam.get("rank")=="FAMILY" and fam.get("status")=="ACCEPTED"
        famkey=int(fam["usageKey"])
        keys=sorted(targets);individual={}
        for k in keys:
            a=api("occurrence/search",{**BASE,"taxonKey":k,"limit":0})
            individual[targets[k]]={"key":k,"dated_georef_hits":int(a["count"])}
        tax.append({"guild":name,"family_key":famkey,"species":aliases,"resolved_keys":keys,"individual":individual})
        if not keys:
            summaries[name]={"status":"no_taxa_resolved"};continue
        result,recs=target_records(keys,name)
        if result["status"]!="retrieved":summaries[name]=result;continue
        counts=Counter((r["ix"],r["iy"]) for r in recs)
        human=Counter((r["ix"],r["iy"]) for r in recs if r["basis"]=="HUMAN_OBSERVATION")
        recent=Counter((r["ix"],r["iy"]) for r in recs if r["year"]>=2010)
        certain=Counter((r["ix"],r["iy"]) for r in recs if r["uncertainty_known"])
        spcounts=Counter(r["species_key"] for r in recs)
        q=f[[domain(name,x,y) for x,y in zip(f.lon,f.lat)]].copy()
        q["case_hits"]=[counts[(i,j)] for i,j in zip(q.ix,q.iy)]
        cases=q[q.case_hits>0].copy()
        blocks=sorted(cases.block.unique())
        result.update({"n_case_cells_in_trait_frame":len(cases),"case_blocks":len(blocks),"retained_case_hits_in_frame":int(cases.case_hits.sum()),"retained_records_by_resolved_species":{targets[k]:spcounts[k] for k in keys},"outside_trait_frame_cell_count":len(counts)-len(cases),"case_cells_with_human_obs":sum(human[(i,j)]>0 for i,j in zip(cases.ix,cases.iy)),"case_cells_recent2010":sum(recent[(i,j)]>0 for i,j in zip(cases.ix,cases.iy)),"case_cells_known_uncertainty":sum(certain[(i,j)]>0 for i,j in zip(cases.ix,cases.iy)),"case_cells_with_host_family":int((cases[name+"_host_known"]>0).sum()),"case_cells_with_strict_exposed_host":int((cases[name+"_host_strict_exposed"]>0).sum()),"case_cells_with_original_exposed_host":int((cases[name+"_host_original_exposed"]>0).sum()),"case_cells_with_sheltered_host":int((cases[name+"_host_sheltered"]>0).sum())})
        # Uniform hash-order background in occupied coarse blocks. Selection never uses foam traits.
        for b in blocks:
            rr=q[(q.block==b)&(q.case_hits==0)].to_dict("records")
            rr.sort(key=lambda r:hashlib.sha256(f'v3.0:{name}:{r["ix"]}:{r["iy"]}'.encode()).hexdigest())
            # A case-conditioned geographical frame, not a random global sample.
            p=min(len(rr),MAX_CONTROL_PER_BLOCK)
            for r in rr[:p]+cases[cases.block==b].to_dict("records"):
                i,j=int(r["ix"]),int(r["iy"])
                r.update({"guild":name,"family_key":famkey,"case":int(r["case_hits"]>0),"control_sampling_fraction":p/len(rr) if len(rr) else 0,"human_case_hits":human[(i,j)],"recent_case_hits":recent[(i,j)],"known_uncertainty_case_hits":certain[(i,j)],"case_species_keys":sorted({r2["species_key"] for r2 in recs if (r2["ix"],r2["iy"])==(i,j)})})
                samples.append(r)
        result["prequery_background_cells"]=sum(r["guild"]==name and r["case"]==0 for r in samples)
        summaries[name]=result
    dump(OUT/"frozen_sample.json",{"frame":info,"taxonomy":tax,"target_support":summaries,"rows":samples})
    print("MACRO_SUPPORT "+json.dumps({"frame":info,"taxonomy":tax,"target_support":summaries,"n_grid_guild_pairs":len(samples)},ensure_ascii=False,allow_nan=False),flush=True)
def collect(shard,nshards):
    a=json.loads((OUT/"frozen_sample.json").read_text());rows=[r for i,r in enumerate(a["rows"]) if i%nshards==shard]
    p=OUT/f"background_{shard}.jsonl";p.write_text("")
    for i,r in enumerate(rows):
        try:
            d=api("occurrence/search",{**BASE,"geometry":polygon(r),"taxonKey":r["family_key"],"limit":0})
            hits=int(d["count"])
            if hits<r["case_hits"]:raise ValueError("family count smaller than focal retained count")
            z={**r,"family_hits":hits,"background_status":"retrieved"}
        except Exception as e:z={**r,"family_hits":None,"background_status":"failed","error":repr(e)}
        with p.open("a") as h:h.write(json.dumps(z,ensure_ascii=False,allow_nan=False)+"\n")
        if (i+1)%10==0 or i+1==len(rows):print("BACKGROUND_PROGRESS",shard,i+1,len(rows),flush=True)
def matched_diagnostic(g,name):
    # Every case weighted equally, controls weighted by measured family record counts and
    # inverse sampling probability. This is a descriptive survey-record availability contrast.
    q=g[(g.background_status=="retrieved")&(g.family_hits>=5)].copy()
    x=name+"_host_strict_exposed";h=name+"_host_known"
    q["exposed_fraction"]=q[x]/q.known_frogs
    q["host_fraction"]=q[h]/q.known_frogs
    q["host_strict_fraction"]=np.where(q[h]>0,q[x]/q[h],0)
    rows=[]
    for b,a in q.groupby("block"):
        pos=a[a.case==1];neg=a[a.case==0]
        if not len(pos) or not len(neg):continue
        w=neg.family_hits.to_numpy()/neg.control_sampling_fraction.to_numpy()
        z={"block":b,"cases":len(pos),"background":len(neg)}
        for k in ("exposed_fraction","host_fraction","host_strict_fraction",x,h):
            z[k+"_case_mean"]=float(pos[k].mean())
            z[k+"_background_family_weighted_mean"]=float(np.average(neg[k],weights=w))
            z[k+"_delta"]=z[k+"_case_mean"]-z[k+"_background_family_weighted_mean"]
        rows.append(z)
    return q,rows
def climate(f):
    """WorldClim 2.1 1970-2000 baseline; do not extrapolate local foam microclimate."""
    from global_range_v1_4 import get,PROVENANCE
    import rasterio
    url="https://geodata.ucdavis.edu/climate/worldclim/2_1/base/wc2.1_10m_bio.zip"
    p=get(url,"wc2.1_10m_bio.zip",65_000_000)
    c=pd.read_csv(OUT/"native_climate_frame.csv").merge(f[["ix","iy"]].drop_duplicates(),on=["ix","iy"],validate="many_to_one")
    w=np.cos(np.deg2rad(c.y));c["w"]=w
    with zipfile.ZipFile(p) as z:
        for k in (1,4,12,15):
            fname="wc2.1_10m_bio_"+str(k)+".tif"
            assert fname in z.namelist()
            with rasterio.MemoryFile(z.read(fname)) as m:
                with m.open() as ds:
                    assert ds.crs.to_epsg()==4326
                    vals=np.array([float(v[0]) if not np.ma.is_masked(v[0]) else np.nan for v in ds.sample(list(zip(c.x,c.y)),masked=True)])
                    vals[(vals<-1e4)|~np.isfinite(vals)]=np.nan
                    c["bio"+str(k)]=vals
    cols=["bio1","bio4","bio12","bio15"]
    valid=c[cols].notna().all(axis=1)
    c=c[valid].copy()
    for k in cols:c[k+"_w"]=c[k]*c.w
    x=c.groupby(["ix","iy"])[["w"]+[k+"_w" for k in cols]].sum().reset_index()
    for k in cols:x[k]=x[k+"_w"]/x.w
    return x[["ix","iy"]+cols],{"status":"retrieved","source":PROVENANCE["wc2.1_10m_bio.zip"],"valid_native_centers":len(c),"valid_grids":len(x)}
def fit(g,name):
    """Spatial leave-one-block-out presence-record vs sampled background discrimination."""
    from sklearn.linear_model import LogisticRegression
    from sklearn.preprocessing import StandardScaler
    from sklearn.metrics import log_loss,roc_auc_score
    cols=["bio1","bio4","bio12","bio15"]
    g=g.dropna(subset=cols).copy()
    blocks=[b for b,q in g.groupby("block") if q.case.nunique()==2]
    g=g[g.block.isin(blocks)]
    cases=int(g.case.sum());controls=len(g)-cases
    if cases<MIN_CASES or controls<MIN_CONTROLS or len(blocks)<MIN_BLOCKS:return {"status":"insufficient_support","cases":cases,"controls":controls,"blocks":len(blocks)}
    g["log_effort"]=np.log1p(g.family_hits);g["log_frog"]=np.log1p(g.all_range_frogs)
    g["log_host"]=np.log1p(g[name+"_host_known"]);g["strict_exposed_fraction"]=g[name+"_host_strict_exposed"]/g.known_frogs
    base=cols+["lat","lon","log_effort","log_frog","log_host","known_fraction"];full=base+["strict_exposed_fraction"]
    # Equal case/control weight per block for discrimination, not a prevalence model.
    folds=[]
    for b in blocks:
        tr=g[g.block!=b];te=g[g.block==b];y=te.case.to_numpy()
        row={"block":b,"cases":int(y.sum()),"controls":int((y==0).sum())}
        for label,col in [("baseline",base),("full",full)]:
            ss=StandardScaler().fit(tr[col]);m=LogisticRegression(C=1,max_iter=2000,class_weight="balanced").fit(ss.transform(tr[col]),tr.case)
            pred=m.predict_proba(ss.transform(te[col]))[:,1]
            row[label+"_auc"]=float(roc_auc_score(y,pred));row[label+"_logloss"]=float(log_loss(y,pred,labels=[0,1],sample_weight=np.where(y==1,.5/y.sum(),.5/(y==0).sum())))
        folds.append(row)
    return {"status":"exploratory_case_background_discrimination","cases":cases,"controls":controls,"blocks":len(blocks),"baseline_auc":float(np.mean([r["baseline_auc"] for r in folds])),"full_auc":float(np.mean([r["full_auc"] for r in folds])),"baseline_balanced_logloss":float(np.mean([r["baseline_logloss"] for r in folds])),"full_balanced_logloss":float(np.mean([r["full_logloss"] for r in folds])),"folds":folds,"scope":"Known-target-record cells vs family-surveyed sampled background, not confirmed absence, prevalence, visual behavior, or cause."}
def analyze():
    f=json.loads((OUT/"frozen_sample.json").read_text());rows=[]
    for p in sorted(OUT.glob("background_*.jsonl")):rows.extend(json.loads(l) for l in p.read_text().splitlines() if l.strip())
    key=lambda r:(r["guild"],r["ix"],r["iy"])
    assert len(rows)==len({key(r) for r in rows}) and {key(r) for r in rows}=={key(r) for r in f["rows"]}
    report={"status":"recipient_macro_coverage_and_case_background_pilot","frame":f["frame"],"taxonomy":f["taxonomy"],"target_support":f["target_support"],"n_completed":len(rows),"groups":{}}
    if not rows:
        report["climate"]={"status":"not_attempted_no_cases"};dump(OUT/"summary.json",report);print("MACRO_RESULT "+json.dumps(report,allow_nan=False),flush=True);return
    df=pd.DataFrame(rows);df.to_csv(OUT/"case_background.csv",index=False)
    subsets={}
    for name,g in df.groupby("guild"):
        q,rr=matched_diagnostic(g,name);subsets[name]=q
        report["groups"][name]={"n":len(g),"queries_succeeded":int(g.background_status.eq("retrieved").sum()),"supported_cases":int(q.case.sum()),"supported_background":int((q.case==0).sum()),"paired_blocks":len(rr),"block_diagnostics":rr,"block_balanced_deltas":{k:float(np.mean([r[k] for r in rr])) for k in rr[0] if k.endswith("_delta")} if rr else {},"positive_exposed_fraction_blocks":sum(r["exposed_fraction_delta"]>0 for r in rr),"model":{"status":"insufficient_support_before_climate"}}
    # Climate retrieval only if at least one group can pass the necessary model support gate.
    viable=[n for n,q in subsets.items() if int(q.case.sum())>=MIN_CASES and int((q.case==0).sum())>=MIN_CONTROLS and report["groups"][n]["paired_blocks"]>=MIN_BLOCKS]
    report["climate"]={"status":"not_attempted_support_gate_failed"}
    if viable:
        try:
            c,meta=climate(df[df.guild.isin(viable)]);report["climate"]=meta
            c.to_csv(OUT/"climate.csv",index=False)
            for n in viable:report["groups"][n]["model"]=fit(subsets[n].merge(c,on=["ix","iy"],how="left",validate="many_to_one"),n)
        except Exception as e:report["climate"]={"status":"failed","error":repr(e)}
    report["limits"]=["Historical 0.5-degree frog range centers, exact historical traits; missing traits not absence. Strict E excludes any ground or uncertain mode; not measured nests.","Case-conditioned geographical frame; controls are background where same family observed, not verified absences. Counts reflect observer effort, collection and taxonomic history, possibly host-rearing records.","Two guilds are two lineage-specific tests, not seven independent origins; synonym ambiguity excluded.","Matched block descriptive comparisons are not climate-controlled or causal; model only if prespecified support gate passes. No land-cover covariates in this pilot.","No animal visual response, foam visitation by Pieridae, egg fertilization, population density, actual resource supply or global causality."]
    dump(OUT/"summary.json",report)
    compact={k:v for k,v in report.items() if k!="taxonomy"}
    print("MACRO_RESULT "+json.dumps(compact,ensure_ascii=False,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("task",choices=["prepare","collect","analyze"]);p.add_argument("--shard",type=int,default=0);p.add_argument("--nshards",type=int,default=3);a=p.parse_args()
    if a.task=="prepare":prepare()
    elif a.task=="collect":collect(a.shard,a.nshards)
    else:analyze()
