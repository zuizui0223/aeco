#!/usr/bin/env python3
"""V4.3: public archived GBIF voucher records, explicit alternative quality screen.
Not a reconstruction of the published curated CSV or a complete survey."""
import hashlib,io,json,urllib.request,urllib.parse,zipfile
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
import architecture_global_points_v4_2 as prev
from builder_redundancy_v3_2 import get_frame

OUT=Path("results/v4.3")
KEY="0036546-240321170329656"
DOI="10.15468/dl.gv57xr"
META=f"https://api.gbif.org/v1/occurrence/download/{KEY}"
EXPECTED_ROWS=2239932
MAX_ARCHIVE=800_000_000
MAX_UNCOMPRESSED=8_000_000_000
SEED=20261214
BAD_ISSUES={
 "COORDINATE_INVALID","COORDINATE_OUT_OF_RANGE","ZERO_COORDINATE",
 "COUNTRY_COORDINATE_MISMATCH","CONTINENT_COORDINATE_MISMATCH",
 "COORDINATE_REPROJECTION_FAILED","PRESUMED_NEGATED_LATITUDE",
 "PRESUMED_NEGATED_LONGITUDE","PRESUMED_SWAPPED_COORDINATE",
 "GEODETIC_DATUM_INVALID","COORDINATE_REPROJECTION_SUSPICIOUS",
 "COORDINATE_ROUNDED","PRESUMED_SWAPPED_COORDINATES",
 "COUNTRY_MISMATCH","TAXON_MATCH_HIGHERRANK","TAXON_MATCH_FUZZY",
 "TAXON_MATCH_NONE"
}
FIELDS=["species","family","order","year","decimalLatitude","decimalLongitude",
        "coordinateUncertaintyInMeters","basisOfRecord","occurrenceStatus",
        "issue","license","datasetKey"]

def req(url):
    return urllib.request.Request(url,headers={"User-Agent":prev.USER_AGENT,"Accept":"*/*","Accept-Encoding":"identity"})

def download():
    audit={"metadata_url":META,"download_key":KEY,"doi":DOI,"status":"unrecovered"}
    p=OUT/"gbif_archive.tmp"
    try:
        raw,final=prev.get_small(META)
        m=json.loads(raw)
        audit["metadata_sha256"]=hashlib.sha256(raw).hexdigest()
        audit["metadata"]={k:m.get(k) for k in ("key","doi","status","size","totalRecords","downloadLink")}
        assert m.get("key")==KEY and str(m.get("doi","")).lower().removeprefix("https://doi.org/")==DOI
        assert m.get("status")=="SUCCEEDED"
        assert int(m.get("totalRecords",-1))==EXPECTED_ROWS,"published record count mismatch"
        size=int(m.get("size",-1));assert 0<size<=MAX_ARCHIVE,"archive exceeds transfer cap or missing size"
        url=m.get("downloadLink")
        u=urllib.parse.urlparse(url)
        assert u.scheme=="https" and (u.hostname=="gbif.org" or u.hostname.endswith(".gbif.org"))
        h=hashlib.sha256();n=0
        with urllib.request.urlopen(req(url),timeout=90) as response,p.open("wb") as f:
            audit["archive_final_url"]=response.geturl()
            while True:
                x=response.read(1024*1024)
                if not x:break
                n+=len(x)
                if n>MAX_ARCHIVE or n>size:raise ValueError("archive transfer bound exceeded")
                h.update(x);f.write(x)
        assert n==size,"archive size mismatch"
        with zipfile.ZipFile(p) as z:
            candidates=[x for x in z.infolist() if Path(x.filename).name.lower() in {"occurrence.txt",KEY.lower()+".csv"}]
            if not candidates:
                candidates=[x for x in z.infolist() if Path(x.filename).suffix.lower()==".csv" and not any(k in Path(x.filename).name.lower() for k in ("citation","rights","dataset","metadata","multimedia","verbatim"))]
            assert len(candidates)==1,"ambiguous occurrence member"
            a=candidates[0];assert 0<a.file_size<=MAX_UNCOMPRESSED
            audit.update(status="archive_recovered",archive_bytes=n,archive_sha256=h.hexdigest(),
                         member=a.filename,member_bytes=a.file_size,member_crc32=f"{a.CRC:08x}")
        return p,audit
    except Exception as e:
        p.unlink(missing_ok=True);audit.update(status="unrecovered",error=repr(e))
        return None,audit

def filter_points(path,audit,t,*,quoting=0,skip_blank_lines=True,point_sink=None):
    family=t.set_index("species").family_as_used
    count=Counter();license_counts=Counter();datasets=set()
    parts=[];strict_parts=[]
    with zipfile.ZipFile(path) as z:
        name=audit["member"]
        # GBIF simple CSV and DWCA interpreted occurrence tables are tab-separated.
        with z.open(name) as f:
            header=f.readline(1_000_000).decode("utf-8-sig").rstrip("\r\n").split("\t")
        lower=[k.strip().lower() for k in header]
        assert len(set(lower))==len(lower),"duplicate header names"
        actual={k:header[lower.index(k.lower())] for k in FIELDS if k.lower() in lower}
        assert len(actual)==len(FIELDS),("missing fields",sorted(set(FIELDS)-set(actual)))
        rename={v:k for k,v in actual.items()}
        with z.open(name) as f:
            for chunk in pd.read_csv(f,sep="\t",usecols=list(rename),dtype=str,
                    keep_default_na=False,encoding="utf-8-sig",chunksize=100000,quoting=quoting,skip_blank_lines=skip_blank_lines):
                d=chunk.rename(columns=rename)
                count["raw_rows"]+=len(d)
                d["species"]=d.species.str.replace("_"," ",regex=False).str.strip().str.replace(r"\s+"," ",regex=True)
                d=d.loc[d.order.str.casefold().eq("anura")]
                count["anura"]+=len(d)
                d=d.loc[d.basisOfRecord.str.upper().eq("PRESERVED_SPECIMEN")&d.occurrenceStatus.str.upper().eq("PRESENT")]
                count["preserved_present"]+=len(d)
                d=d.loc[d.species.isin(family.index)]
                count["exact_name_match"]+=len(d)
                d=d.loc[d.family.str.strip().eq(d.species.map(family))]
                count["family_match"]+=len(d)
                for k in ("year","decimalLatitude","decimalLongitude","coordinateUncertaintyInMeters"):
                    d[k+"_numeric"]=pd.to_numeric(d[k],errors="coerce")
                y=d.year_numeric;lat=d.decimalLatitude_numeric;lon=d.decimalLongitude_numeric
                good=y.between(1800,2024)&(y==np.floor(y))&lat.between(-86,86)&lon.between(-180,180)&~((lat==0)&(lon==0))
                d=d.loc[good];count["valid_year_coordinates"]+=len(d)
                bad=d.issue.str.upper().str.split(r"[;,|\s]+").map(lambda q:bool(set(q)&BAD_ISSUES))
                d=d.loc[~bad];count["issue_screen"]+=len(d)
                u=d.coordinateUncertaintyInMeters_numeric
                missing=d.coordinateUncertaintyInMeters.str.strip().eq("")
                d=d.loc[missing | u.between(0,50000)]
                count["uncertainty_screen"]+=len(d)
                # No redistribution of source records. Screen licenses explicitly.
                lic=d.license.str.lower().str.strip().str.rstrip("/")
                allowed=lic.str.fullmatch(r"(?:https?://creativecommons\.org/(?:licenses/(?:by|by-nc)/4\.0|publicdomain/zero/1\.0)|cc[_ -]?(?:by[_ -]?nc|by|0)[_ -]?(?:4\.0|1\.0)?)")
                allowed=allowed|lic.isin(["cc0_1_0","cc_by_4_0","cc_by_nc_4_0"])
                d=d.loc[allowed];count["licensed_rows"]+=len(d)
                license_counts.update(d.license.tolist());datasets.update(d.datasetKey.unique())
                q=d[["species","decimalLongitude_numeric","decimalLatitude_numeric","year_numeric"]].copy()
                q.columns=["species","Longitude","Latitude","year"]
                if point_sink is not None:
                    point_sink(q.assign(error=d.coordinateUncertaintyInMeters_numeric))
                parts.append(q)
                known=d.coordinateUncertaintyInMeters_numeric.between(0,50000)
                strict_parts.append(q.loc[known])
        # End-of-member read verifies ZIP CRC; metadata count must reconcile.
    assert count["raw_rows"]==EXPECTED_ROWS,("row count",count["raw_rows"])
    def aggregate(ps):
        q=pd.concat(ps,ignore_index=True).drop_duplicates()
        p=q.groupby(["species","Longitude","Latitude"],as_index=False,sort=True).size().rename(columns={"size":"Counts"})
        return p
    p=aggregate(parts);strict=aggregate(strict_parts)
    audit2={"status":"schema_and_count_reconciled","fields":actual,"step_counts":dict(count),
       "licenses_retained":dict(license_counts),"datasets_retained":len(datasets),
       "primary_species":int(p.species.nunique()),"primary_locality_year":int(p.Counts.sum()),
       "primary_species_locality":len(p),"known_uncertainty_species":int(strict.species.nunique()),
       "known_uncertainty_locality_year":int(strict.Counts.sum())}
    return p,strict,audit2

def biotime():
    urls=["https://biotime.st-andrews.ac.uk/dl_request.php?dl=metadata_csv",
          "https://zenodo.org/records/15222193/files/biotime_v2_metadata_15April25.csv?download=1"]
    attempts=[]
    for url in urls:
        row={"url":url}
        try:
            raw,final=prev.get_small(url,5_000_000)
            md5=hashlib.md5(raw).hexdigest()
            row.update(final_url=final,md5=md5,bytes=len(raw))
            assert md5=="3daed71ed554888309f9f2443a847bea","not the pinned 2025 metadata release"
            d=pd.read_csv(io.BytesIO(raw),dtype=str,keep_default_na=False)
            tax=[c for c in d.columns if "tax" in c.lower() and d[c].str.contains("amphib",case=False,regex=False).any()]
            ids=[c for c in d.columns if c.lower().replace("_","").replace(" ","")=="studyid"]
            row.update(status="metadata_recovered",columns=list(d.columns),rows=len(d),taxon_columns=tax,study_id_columns=ids)
            if tax and len(ids)==1:
                m=np.logical_or.reduce([d[c].str.contains("amphib",case=False,regex=False).to_numpy() for c in tax])
                cols=[c for c in d.columns if c in ids+tax or c.lower().strip() in {"realm","biome","climate","license","licence","data_license"}]
                row.update(amphibian_study_ids=sorted(d.loc[m,ids[0]].unique()),amphibian_studies=int(d.loc[m,ids[0]].nunique()))
                pd.DataFrame(d.loc[m,cols].drop_duplicates()).to_csv(OUT/"biotime_amphibian_metadata.csv",index=False)
            attempts.append(row)
            return {"status":"metadata_recovered","attempts":attempts}
        except Exception as e:row.update(status="failed",error=repr(e));attempts.append(row)
    return {"status":"unrecovered","attempts":attempts}

def main():
    OUT.mkdir(parents=True,exist_ok=True);prev.OUT=OUT
    report={"status":"voucher_archive_feasibility","biotime":biotime(),
      "primary":"Alternative public GBIF 2024 voucher archive, fixed quality screen, 200 km >=50 unique locality-year records and >=10 localities, shared historical trait universe, point-derived geography vs 499 matched-size partitions",
      "limits":["Not the authors' processed 2025 data; not a reconstruction of their cleaning pipeline.",
        "No exact source-name synonyms inferred; use only historical family-consistent names.",
        "Missing coordinate uncertainty permitted in primary, known <=50 km only in sensitivity.",
        "No correction for detectability or effort; no standardized local inventory or true absence.",
        "Same historical traits; occurrence archive may contribute to range maps. No independent trait validation.",
        "Archive DOI and underlying data providers require citation; no raw records exported."] ,
      "results":{}}
    path,source=download();report["source"]=source
    if path is not None:
        try:
            t,M,d=get_frame()
            p,q,audit=filter_points(path,source,t)
            report["quality_screen"]=audit
            for i,(frame,scale,k,geo) in enumerate([(p,200,50,"point_region"),(p,100,50,"point_region"),(q,200,50,"point_region"),(p,200,100,"point_region")]):
                name=["primary","100km","known_uncertainty","100_counts"][i]
                report["results"][name]=prev.run(frame,t,M,d,scale,k,geo,SEED+i,name)
            report["status"]="alternative_voucher_diagnostic_executed"
        except Exception as e:report["processing_error"]=repr(e)
        finally:path.unlink(missing_ok=True)
    (OUT/"summary.json").write_text(json.dumps(report,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
    print("VOUCHER_ARCHIVE_RESULT",json.dumps(report,ensure_ascii=False,allow_nan=False),flush=True)

if __name__=="__main__":main()
