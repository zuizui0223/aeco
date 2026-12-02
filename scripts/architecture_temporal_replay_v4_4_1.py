#!/usr/bin/env python3
"""V4.4.1: replay original temporal pilot; audit individual-study CSVs and
run a separate support-gated matched recorded-event pilot for BioTIME 341."""
import hashlib,io,json,re
from pathlib import Path
import numpy as np
import pandas as pd
import architecture_temporal_v4_4 as v44

OUT=Path("results/v4.4.1")
META="https://biotime.st-andrews.ac.uk/dl_request.php?dl=metadata_csv"
RAW="https://biotime.st-andrews.ac.uk/dl_request.php?dl=rawdata&study="
MD5="3daed71ed554888309f9f2443a847bea"
COLS=["ABUNDANCE","BIOMAS","valid_name","SAMPLE_DESC","LATITUDE","LONGITUDE","DAY","MONTH","YEAR"]
EXPECTED_TAXA={341:64,403:16,663:33,693:65}
PERMISSIONS={341:"PDDL",403:"PDDL",663:"CC- BY",693:"U.S. Public Domain"}
SEED=20261216

def read_meta():
    raw,_=v44.base.fetch(META,max_bytes=5000000)
    assert hashlib.md5(raw).hexdigest()==MD5
    md=pd.read_csv(io.BytesIO(raw),dtype=str,keep_default_na=False)
    for sid,perm in PERMISSIONS.items():
        a=md[md.STUDY_ID==str(sid)].drop_duplicates()
        assert len(a)==1 and a.PERMISSIONS.iat[0]==perm
    return md

def load_study(sid):
    h,n=v44.BIO[sid]
    raw,meta=v44.base.fetch(RAW+str(sid),max_bytes=80000000)
    assert hashlib.sha256(raw).hexdigest()==h,("study bytes changed",sid)
    d=pd.read_csv(io.BytesIO(raw),dtype=str,keep_default_na=False,encoding="utf-8-sig")
    assert list(d.columns)==COLS and len(d)==n
    # Study identity comes from the exact public individual-study URL and
    # pinned bytes, not an invented source study_id column.
    d["taxon"]=d.valid_name.map(v44.base.norm)
    d["plot"]=d.SAMPLE_DESC.str.strip()
    assert d.taxon.ne("").all()
    for k in ["YEAR","MONTH","DAY","ABUNDANCE","LATITUDE","LONGITUDE"]:
        d[k+"_n"]=pd.to_numeric(d[k],errors="coerce")
    z=pd.DataFrame({k.lower():d[k+"_n"] for k in ["YEAR","MONTH","DAY"]})
    d["date"]=pd.to_datetime(z,errors="coerce")
    d["valid_abundance"]=np.isfinite(d.ABUNDANCE_n)&(d.ABUNDANCE_n>=0)
    d["positive"]=d.valid_abundance&(d.ABUNDANCE_n>0)
    return d,{"source_url":RAW+str(sid),"sha256":h,"bytes":len(raw),"rows":len(d)}

def census(d,source,t,sid):
    names=sorted(d.taxon.unique());p=d.loc[d.positive]
    pn=sorted(p.taxon.unique());known=[n for n in pn if n in t.index]
    builders=t.loc[known];builders=builders[builders.built_n>0]
    # Feasibility only: the distinct combinations below are not assumed to
    # be complete survey events or repeated permanent sites.
    a=d[d.date.notna()&d["plot"].ne("")]
    coord=d.LATITUDE_n.between(-90,90)&d.LONGITUDE_n.between(-180,180)
    return dict(source,status="schema_reconciled",study_id=sid,
         expected_page_taxa=EXPECTED_TAXA[sid],raw_taxon_labels=len(names),
         positive_taxon_labels=len(pn),positive_rows=len(p),
         nonpositive_valid_rows=int((d.valid_abundance&~d.positive).sum()),
         invalid_abundance_rows=int((~d.valid_abundance).sum()),
         missing_plot_rows=int(d["plot"].eq("").sum()),
         invalid_full_date_rows=int(d.date.isna().sum()),
         valid_coordinate_rows=int(coord.sum()),
         distinct_recorded_plot_labels=int(a["plot"].nunique()),
         distinct_label_date_combinations=len(a[["plot","date"]].drop_duplicates()),
         years=sorted(d.YEAR_n.dropna().unique().tolist()),
         positive_trait_matched=len(known),
         documented_builder_taxa=len(builders),
         builder_families=builders.family_as_used.value_counts().to_dict(),
         unmatched_positive_taxon_labels=[n for n in pn if n not in t.index])

def pilot341(d,t,cats):
    # Source public methods specify 42 plots A_1--G_42, 6 per protected
    # area, December-February in seasons 2014/15 and 2015/16.
    # Fail closed if these unit/date semantics cannot be reconciled.
    p=d.copy()
    assert p["plot"].str.fullmatch(r"[A-G]_[1-9][0-9]?").all(),"sample_desc not the documented plot code"
    sites=sorted(p["plot"].unique())
    assert len(sites)==42 and sorted(int(x.split("_")[1]) for x in sites)==list(range(1,43))
    assert all(sum(x.startswith(a+"_") for x in sites)==6 for a in "ABCDEFG")
    assert p.date.notna().all() and p.valid_abundance.all(),"invalid dates or abundance"
    assert p.ABUNDANCE_n.eq(np.floor(p.ABUNDANCE_n)).all(),"not individual counts"
    assert p.MONTH_n.isin([12,1,2]).all(),"unexpected survey month"
    p["season"]=p.YEAR_n.astype(int)-(p.MONTH_n!=12).astype(int)
    assert set(p.season)=={2014,2015},"unexpected season labels"
    # Exact same count of recorded distinct dates within each plot/month.
    # This does not recover survey events omitted from a positive-record table.
    # Select dates with deterministic hashes, not taxonomic outcomes.
    events=p[["plot","season","date","MONTH_n"]].drop_duplicates()
    selected=[];eligible=[];n_by_plot=[]
    for site in sites:
        e=events[events["plot"]==site]
        parts=[]
        for m in (12,1,2):
            a=e[(e.season==2014)&(e.MONTH_n==m)]
            b=e[(e.season==2015)&(e.MONTH_n==m)]
            k=min(len(a),len(b))
            if k==0:break
            for g in (a,b):
                g=g.assign(rank=[hashlib.sha256(f"AECO341:{site}:{date}".encode()).hexdigest() for date in g.date])
                parts.append(g.sort_values("rank").head(k).drop(columns="rank"))
        if len(parts)!=6:continue
        chosen=pd.concat(parts,ignore_index=True)
        assert chosen.groupby("season").size().nunique()==1
        selected.append(chosen);eligible.append(site);n_by_plot.append(len(chosen)//2)
    result={"status":"no_matched_recorded_dates","source_plots":42,"matched_plots":len(eligible),
            "matched_recorded_days_per_period":n_by_plot,
            "note":"Matched distinct dates with records, not independently confirmed identical effort."}
    if not selected:return result
    events=pd.concat(selected,ignore_index=True)
    matched=p.merge(events[["plot","season","date"]],on=["plot","season","date"],validate="many_to_one")
    taxa=sorted(matched.taxon.unique())
    families=[t.loc[n,"family_as_used"] if n in t.index else "unknown" for n in taxa]
    P={n:t.loc[n,"portfolio"] for n in taxa if n in t.index}
    pos=matched[matched.positive][["taxon","plot","season"]].drop_duplicates()
    A=np.zeros((len(taxa),len(eligible),2),dtype=bool)
    ni={n:i for i,n in enumerate(taxa)};si={n:i for i,n in enumerate(eligible)}
    for x in pos.itertuples(index=False):A[ni[x.taxon],si[x.plot],int(x.season)-2014]=True
    assert A.sum()==len(pos)
    result["status"]="matched_recorded_day_pilot"
    result["primary"]=v44.test(taxa,families,A,P,cats,"biotime341_historical",SEED,False)
    result["prevalence_sensitivity"]=v44.test(taxa,families,A,P,cats,"biotime341_prevalence",SEED+1,True)
    return result

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    v44.OUT=OUT
    # Exact original V4.4 hypothesis replay, only the documented source labels
    # and anonymous output length corrected.
    v44.main()
    p=OUT/"summary.json"
    result=json.loads(p.read_text())
    result["replay"]="V4.4.1 explicit label spellings only; same source and null"
    result["individual_study_census"]={}
    try:
        read_meta()
        t,cats=v44.base.load_traits();t=t.set_index("species")
        for sid in sorted(v44.BIO):
            try:
                d,src=load_study(sid)
                result["individual_study_census"][str(sid)]=census(d,src,t,sid)
                if sid==341:
                    try:result["biotime341_pilot"]=pilot341(d,t,cats)
                    except Exception as e:result["biotime341_pilot"]={"status":"source_gate_failed","error":repr(e)}
            except Exception as e:result["individual_study_census"][str(sid)]={"status":"unverified","error":repr(e)}
    except Exception as e:result["individual_study_census_error"]=repr(e)
    result["limits"].append("Study 341 is a separate exploratory recorded-date matched pilot; detection, effort and within-study dependencies remain. Other BioTIME studies are schema/trait feasibility only.")
    p.write_text(json.dumps(result,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
    print("TEMPORAL_REPLAY_RESULT",json.dumps(result,ensure_ascii=False,allow_nan=False),flush=True)
if __name__=="__main__":main()
