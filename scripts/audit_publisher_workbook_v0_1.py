#!/usr/bin/env python3
"""Audit the publisher's relocated 2021 workbook without changing historical traits."""
import hashlib,io,json,urllib.request
from collections import Counter
from pathlib import Path
import pandas as pd
from openpyxl import load_workbook
OUT=Path("results/manuscript_v0.1")
URL="https://salamandra-journal.org/images/salamandra/supplements/2021/57-3/SAL-2021-57-3-413_S2.xlsx"
PAGE="https://salamandra-journal.org/volumes/volume-57-2021/issue-57-3/a-revised-classification-of-the-amphibian-reproductive-modes"
OLD_SHA="3ec2b6ab0d457cf6bcd4bcbabd7bf51aa2ea3f1ec898d297f1f68a46a883b964"
CSV_SHA="dbf2eff9d9f4a476dcaef3c1a5c2f00e05859a93b14e582cde9e26630af0af43"
def sha(b):return hashlib.sha256(b).hexdigest()
def marker(v):
    if v is None:return ""
    return str(v).strip()
def main():
    OUT.mkdir(parents=True,exist_ok=True)
    r={"status":"unverified","publisher_page":PAGE,"workbook_url":URL,"historical_raw_sha256":OLD_SHA,"historical_normalized_sha256":CSV_SHA}
    try:
        old=Path("scratch/v3.0_traits/nunes2021_traits.csv").read_bytes()
        assert sha(old)==CSV_SHA
        t=pd.read_csv(io.BytesIO(old),dtype=str,keep_default_na=False)
        assert len(t)==2012
        def canonical(s):
            return ";".join(str(i) for i in sorted(int(x) for x in s.split(";") if x))
        expected=Counter((x.species_as_used,x.family_as_used,canonical(x.modes),x.unusual_markers) for x in t.itertuples())
        req=urllib.request.Request(URL,headers={"User-Agent":"AECO/2026 academic source verification"})
        with urllib.request.urlopen(req,timeout=60) as f:
            raw=f.read(12_000_001)
            r.update(final_url=f.geturl(),bytes=len(raw),content_type=f.headers.get("Content-Type"),sha256=sha(raw))
        assert len(raw)<=12_000_000 and raw.startswith(b"PK"),"not a bounded XLSX response"
        w=load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
        r["sheets"]=w.sheetnames
        assert "Table S1" in w.sheetnames
        it=w["Table S1"].iter_rows(values_only=True);next(it);header=next(it)
        assert tuple(header[:3])==("Group","Family","Species"),repr(header[:3])
        col={}
        for i,v in enumerate(header):
            if str(v).strip().isdigit() and 1<=int(str(v).strip())<=74:
                k=int(str(v).strip());assert k not in col;col[k]=i
        assert set(col)==set(range(1,75))
        actual=Counter();other_groups=Counter();missing=0
        for row in it:
            g=str(row[0] or "").strip()
            if g.lower()!="anura":
                if g:other_groups[g]+=1
                continue
            f,n=str(row[1] or "").strip(),str(row[2] or "").strip()
            if not f or not n:missing+=1;continue
            modes=[];unusual=[]
            for k,i in sorted(col.items()):
                v=marker(row[i] if i<len(row) else None)
                if v in {"1","1.0"}:modes.append(k)
                elif v not in {"","0","0.0"}:unusual.append(f"{k}:{v}")
            actual[(n,f,";".join(map(str,modes)),";".join(unusual))]+=1
        w.close()
        def rows(c):
            return [{"species":k[0],"family":k[1],"modes":k[2],"markers":k[3],"count":v} for k,v in sorted(c.items())]
        r.update(byte_identical=r["sha256"]==OLD_SHA,canonical_rows_match=actual==expected,
                 actual_anura_rows=sum(actual.values()),historical_anura_rows=sum(expected.values()),
                 other_groups=dict(other_groups),missing_family_or_species=missing,
                 added_rows=rows(actual-expected),removed_rows=rows(expected-actual),
                 n_modes_35_or_38=sum(v for k,v in actual.items() if set(k[2].split(";"))&{"35","38"}))
        # Never rewrite historical inputs; new file bytes can differ in spreadsheet
        # packaging. Canonical name/family/mode/marker agreement is independently checked.
        if actual==expected:
            r["status"]="byte_and_row_reconciled" if r["byte_identical"] else "canonical_rows_reconciled_new_bytes"
        else:r["status"]="source_rows_differ_review_required"
    except Exception as e:r["error"]=repr(e)
    r["limits"]=["Canonical row agreement checks the historical transcription, not the biological accuracy or completeness of the source.","No automatic correction of historical portfolios or rerunning of ecological tests.","No raw workbook redistributed."]
    (OUT/"publisher_workbook_audit.json").write_text(json.dumps(r,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
    print("PUBLISHER_SOURCE_AUDIT",json.dumps(r,ensure_ascii=False),flush=True)
if __name__=="__main__":main()
