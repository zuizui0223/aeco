#!/usr/bin/env python3
"""V4.3.1: replay the frozen V4.3 diagnostic at the audited archive size.
Only acquisition capacity changes; source identity, filters and tests do not."""
import hashlib,io,json
from pathlib import Path
import pandas as pd
import architecture_voucher_archive_v4_3 as v43

OUT=Path("results/v4.3.1")
SIZE=1131901120
META_SHA="e85478fc95ed1b00bf6c76ae3f1faf3e04b5435fa987b4e37f6c42492b56ef51"
BIO_MD5="3daed71ed554888309f9f2443a847bea"
BIO_IDS={"305","328","341","403","646","663","673","677","679","693","755","762","772","773"}
ORIGINAL_GET=v43.prev.get_small

def guarded_get(url,*args,**kwargs):
    raw,final=ORIGINAL_GET(url,*args,**kwargs)
    if url==v43.META:
        m=json.loads(raw)
        assert m.get("key")==v43.KEY and m.get("doi")==v43.DOI
        assert m.get("status")=="SUCCEEDED"
        assert int(m.get("size",-1))==SIZE
        assert int(m.get("totalRecords",-1))==v43.EXPECTED_ROWS
        assert m.get("downloadLink")=="https://api.gbif.org/v1/occurrence/download/request/0036546-240321170329656.zip"
        # Metadata JSON can change in serialization; assert all relevant identity
        # fields, and record actual SHA separately in V4.3's receipt.
    return raw,final

def biotime_census():
    url="https://biotime.st-andrews.ac.uk/dl_request.php?dl=metadata_csv"
    result={"status":"metadata_unrecovered","url":url}
    try:
        raw,final=ORIGINAL_GET(url,5_000_000)
        h=hashlib.md5(raw).hexdigest()
        assert h==BIO_MD5,("BioTIME release changed",h)
        d=pd.read_csv(io.BytesIO(raw),dtype=str,keep_default_na=False)
        fields=["STUDY_ID","REALM","CLIMATE","TAXA","TITLE","START_YEAR","END_YEAR",
                "NUMBER_OF_SPECIES","NUMBER_OF_SAMPLES","GRAIN_SIZE_TEXT",
                "PERMISSIONS","WEB_LINK","ABUNDANCE_TYPE"]
        assert set(fields)<=set(d.columns)
        a=d.loc[d.STUDY_ID.isin(BIO_IDS),fields].copy()
        assert set(a.STUDY_ID)==BIO_IDS
        assert a.TAXA.str.contains("amphib",case=False,regex=False).all()
        a=a.drop_duplicates().sort_values("STUDY_ID")
        a.to_csv(OUT/"biotime_study_feasibility.csv",index=False)
        result.update(status="metadata_recovered",md5=h,final_url=final,rows=len(a),
                      studies=int(a.STUDY_ID.nunique()),
                      realms=a.REALM.value_counts().to_dict(),
                      missing_permissions=int(a.PERMISSIONS.str.strip().eq("").sum()),
                      study_ids=sorted(BIO_IDS),
                      notes="Metadata only; inspect original study-specific license and access terms before obtaining observations.")
    except Exception as e:result["error"]=repr(e)
    return result

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    v43.OUT=OUT
    v43.MAX_ARCHIVE=SIZE
    v43.prev.get_small=guarded_get
    v43.biotime=biotime_census
    # Existing V4.3 implementation checks size, CRC, row count, schema, quality
    # screens, all common-cell support gates and the original seeds.
    v43.main()
    p=OUT/"summary.json"
    result=json.loads(p.read_text())
    result["replay"]={"expected_archive_bytes":SIZE,"previous_cap_bytes":800000000,
                      "previous_metadata_sha256":META_SHA,
                      "unchanged_quality_and_statistical_protocol":"V4.3",
                      "no_new_download_request":True}
    p.write_text(json.dumps(result,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
if __name__=="__main__":main()
