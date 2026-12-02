#!/usr/bin/env python3
"""V4.3.2: descriptor-driven row reconciliation before frozen voucher test.
Also acquire public BioTIME study schemas, not an unstandardized temporal test."""
import csv,hashlib,io,json,re,zipfile
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree as ET
import numpy as np
import pandas as pd
import architecture_voucher_archive_v4_3 as v43
import architecture_voucher_replay_v4_3_1 as v431
import architecture_survey_validation_v3_9 as traits
from builder_redundancy_v3_2 import get_frame

OUT=Path("results/v4.3.2")
ARCHIVE_SHA="e836c053d9b85b506cc96482959f07b41e09d9c533d78b7be6b433127dae837c"
MEMBER_CRC="033fde75"
MEMBER_BYTES=4186949154
STUDIES={341:1841,403:276,663:530,693:326615}
BIO_META="https://biotime.st-andrews.ac.uk/dl_request.php?dl=metadata_csv"
BIO_RAW="https://biotime.st-andrews.ac.uk/dl_request.php?dl=rawdata&study="
PLOS="https://journals.plos.org/plosone/article/file?type=supplementary&id=10.1371/journal.pone.0214316."

def local(tag):return tag.split("}")[-1]
def unescape(s):return s.replace(r"\t","\t").replace(r"\n","\n").replace(r"\r","\r")
def descriptor(z,name):
    paths=[n for n in z.namelist() if Path(n).name=="meta.xml"]
    assert len(paths)==1
    m=z.read(paths[0]);root=ET.fromstring(m)
    cores=[e for e in root if local(e.tag)=="core"]
    assert len(cores)==1
    c=cores[0];a=c.attrib
    loc=[e.text for e in c.iter() if local(e.tag)=="location"]
    assert loc==[name],("core file",loc)
    assert a.get("rowType","").endswith("Occurrence")
    assert a.get("encoding","").lower().replace("-","")=="utf8"
    assert unescape(a["fieldsTerminatedBy"])=="\t"
    assert unescape(a["linesTerminatedBy"])=="\n"
    assert a.get("ignoreHeaderLines")=="1"
    enclosure=a["fieldsEnclosedBy"]
    assert enclosure in ("",'"'),("unhandled enclosure",enclosure)
    q=csv.QUOTE_NONE if enclosure=="" else csv.QUOTE_MINIMAL
    term={};ids=[]
    for e in c:
        if local(e.tag)=="field" and "index" in e.attrib:
            i=int(e.attrib["index"]);k=e.attrib["term"].rstrip("/").split("/")[-1]
            assert i not in term
            term[i]=k
        if local(e.tag)=="id":ids.append(int(e.attrib["index"]))
    assert len(ids)==1
    return q,term,ids[0],{"meta_sha256":hashlib.sha256(m).hexdigest(),
        "core_attributes":a,"core_file":name,"field_count":len(term),"id_index":ids[0],
        "quoting":"QUOTE_NONE" if q==csv.QUOTE_NONE else "QUOTE_MINIMAL"}

def scan(path,name):
    out={"status":"not_reconciled"}
    with zipfile.ZipFile(path) as z:
        q,term,id_idx,meta=descriptor(z,name);out.update(meta)
        csv.field_size_limit(16_000_000)
        with z.open(name) as f,io.TextIOWrapper(f,encoding="utf-8-sig",errors="strict",newline="") as stream:
            rd=csv.reader(stream,delimiter="\t",quoting=q,quotechar='"',strict=True)
            header=next(rd)
            assert header[id_idx].lower()=="gbifid"
            assert len(set(h.lower() for h in header))==len(header)
            required={k.lower() for k in v43.FIELDS}
            assert required<=set(h.lower() for h in header)
            # Validate descriptor indices for every required field.
            for i,h in enumerate(header):
                if h.lower() in required:
                    assert term.get(i,"").lower()==h.lower(),(h,i,term.get(i))
            width=len(header);rows=0;wrong=0;invalid=0;dupes=0
            ids=set();widths=Counter();selected_quote_edges=Counter()
            selected=[i for i,h in enumerate(header) if h.lower() in required]
            for row in rd:
                rows+=1;widths[len(row)]+=1
                if len(row)!=width:
                    wrong+=1;continue
                s=row[id_idx]
                if not s.isascii() or not s.isdigit() or int(s)<=0:
                    invalid+=1;continue
                k=int(s)
                if k in ids:dupes+=1
                ids.add(k)
                if q==csv.QUOTE_NONE:
                    for j in selected:
                        if row[j].startswith('"') or row[j].endswith('"'):
                            selected_quote_edges[header[j]]+=1
            out.update(header_width=width,logical_rows=rows,physical_lines_including_header=rd.line_num,
                row_width_counts=dict(widths),wrong_width=wrong,invalid_gbif_ids=invalid,
                duplicate_gbif_ids=dupes,unique_gbif_ids=len(ids),
                selected_fields_quote_edges=dict(selected_quote_edges),
                prior_default_pandas_rows=2231184,expected_rows=v43.EXPECTED_ROWS)
        # Completion checks archive member CRC as part of reading the member.
    ok=(rows==v43.EXPECTED_ROWS and wrong==0 and invalid==0 and dupes==0 and len(ids)==rows)
    # If the descriptor says unquoted but essential analytical fields appear
    # quoted, stop for source-specific review rather than silently strip quotes.
    if q==csv.QUOTE_NONE and selected_quote_edges:ok=False
    out["status"]="reconciled" if ok else "not_reconciled"
    return q,out

def selftest():
    # A literal quote in a free-text field can merge two physical TSV rows
    # when a generic CSV reader is applied to an unquoted file.
    raw='id\tremark\tvalue\n1\t"alpha\tA\n2\tomega"\tB\n'
    a=list(csv.reader(io.StringIO(raw),delimiter="\t",quoting=csv.QUOTE_NONE))
    b=list(csv.reader(io.StringIO(raw),delimiter="\t",quoting=csv.QUOTE_MINIMAL))
    assert len(a)==3 and all(len(x)==3 for x in a) and len(b)<len(a)

def bio_sources():
    result={}
    try:
        raw,final=v431.ORIGINAL_GET(BIO_META,5_000_000)
        assert hashlib.md5(raw).hexdigest()==v431.BIO_MD5
        md=pd.read_csv(io.BytesIO(raw),dtype=str,keep_default_na=False)
        t,labels=traits.load_traits();t=t.set_index("species")
    except Exception as e:return {"status":"metadata_or_trait_gate_failed","error":repr(e)}
    for sid,expected in STUDIES.items():
        entry={"url":BIO_RAW+str(sid),"public_page":f"https://biotime.st-andrews.ac.uk/selectStudy.php?study={sid}",
          "page_reported_records":expected}
        try:
            m=md[md.STUDY_ID==str(sid)].drop_duplicates()
            assert len(m)==1
            perm=m.PERMISSIONS.iat[0]
            assert perm in {"PDDL","CC- BY","U.S. Public Domain"},perm
            entry["permissions"]=perm;entry["source_title"]=m.TITLE.iat[0]
            raw,final=v431.ORIGINAL_GET(entry["url"],80_000_000)
            entry.update(sha256=hashlib.sha256(raw).hexdigest(),final_url=final,bytes=len(raw))
            d=pd.read_csv(io.BytesIO(raw),dtype=str,keep_default_na=False)
            cols={k.strip().lower():k for k in d.columns}
            assert len(cols)==len(d.columns)
            assert {"study_id","year","sample_desc","valid_name"}<=set(cols)
            assert set(d[cols["study_id"]].str.strip())=={str(sid)}
            yr=pd.to_numeric(d[cols["year"]],errors="coerce")
            assert yr.notna().all() and (yr==np.floor(yr)).all()
            name=d[cols["valid_name"]].map(traits.norm)
            assert name.ne("").all()
            sp=sorted(set(name));known=[s for s in sp if s in t.index]
            builder=t.loc[known];builder=builder[builder.built_n>0]
            # This is source-schema and matching feasibility only, not a
            # standardized assemblage time series or reconstructed absence.
            entry.update(status="schema_recovered",columns=list(d.columns),rows=len(d),
                page_count_matches=len(d)==expected,years=sorted(yr.astype(int).unique().tolist()),
                distinct_sample_desc=int(d[cols["sample_desc"]].nunique()),
                taxa=len(sp),trait_matched=len(known),builders=len(builder),
                builder_families=builder.family_as_used.value_counts().to_dict(),
                unresolved_exact_names=[s for s in sp if s not in t.index],
                sample_desc_name=m["SAMPLE_DESC_NAME"].iat[0] if "SAMPLE_DESC_NAME" in m else None)
        except Exception as e:entry.update(status="unverified",error=repr(e))
        result[str(sid)]=entry
    # The original S3/S4 are public CC BY and are the same underlying study as
    # BioTIME 663, not independent replications. Do not extract site locations.
    for key,table in [("lima_S3","s003"),("lima_S4","s004")]:
        e={"url":PLOS+table,"doi":"10.1371/journal.pone.0214316."+table}
        try:
            raw,final=v431.ORIGINAL_GET(e["url"],10_000_000)
            e.update(final_url=final,sha256=hashlib.sha256(raw).hexdigest(),bytes=len(raw))
            s=traits.workbook(raw,key+".xlsx")
            e.update(status="schema_recovered",sheets=[{"name":k,"rows":int(v.shape[0]),"columns":int(v.shape[1]),
                "header_preview":v.iloc[:5,:12].fillna("").astype(str).values.tolist()} for k,v in s.items()])
        except Exception as x:e.update(status="unverified",error=repr(x))
        result[key]=e
    return result

def main():
    OUT.mkdir(parents=True,exist_ok=True);selftest()
    report={"status":"dwca_row_reconciliation_and_temporal_source_feasibility","results":{},
       "limits":["No ecological calculation if archive identity or row count cannot be independently reconciled.",
         "Descriptor-driven parser only; retain all V4.3 quality screens and nulls.",
         "BioTIME and Lima S3 source schema audit, not evidence of temporal structural maintenance."] }
    report["biotime_sources"]=bio_sources()
    # Save interim audit so it is preserved even if large file processing fails.
    (OUT/"summary.json").write_text(json.dumps(report,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
    v43.OUT=OUT;v43.prev.OUT=OUT;v43.MAX_ARCHIVE=v431.SIZE
    v43.prev.get_small=v431.guarded_get
    path,src=v43.download();report["source"]=src
    if path is not None:
        try:
            assert src["archive_sha256"]==ARCHIVE_SHA
            assert src["member_crc32"]==MEMBER_CRC and src["member_bytes"]==MEMBER_BYTES
            q,a=scan(path,src["member"]);report["row_audit"]=a
            (OUT/"row_audit.json").write_text(json.dumps(a,indent=2,allow_nan=False)+"\n")
            if a["status"]=="reconciled":
                t,M,d=get_frame()
                p,pstrict,quality=v43.filter_points(path,src,t,quoting=q,skip_blank_lines=False)
                report["quality_screen"]=quality
                for i,(frame,scale,k,geo) in enumerate([(p,200,50,"point_region"),(p,100,50,"point_region"),(pstrict,200,50,"point_region"),(p,200,100,"point_region")]):
                    name=["primary","100km","known_uncertainty","100_counts"][i]
                    report["results"][name]=v43.prev.run(frame,t,M,d,scale,k,geo,v43.SEED+i,name)
                report["status"]="alternative_voucher_diagnostic_executed"
        except Exception as e:report["processing_error"]=repr(e)
        finally:path.unlink(missing_ok=True)
    (OUT/"summary.json").write_text(json.dumps(report,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
    print("DWCA_AUDIT_RESULT",json.dumps({"status":report["status"],"row_audit":report.get("row_audit"),"processing_error":report.get("processing_error"),"bio_status":{k:v.get("status") for k,v in report["biotime_sources"].items() if isinstance(v,dict)}},allow_nan=False),flush=True)
if __name__=="__main__":main()
