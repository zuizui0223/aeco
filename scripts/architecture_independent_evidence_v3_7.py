#!/usr/bin/env python3
"""Targeted lineage conditioning and independent source acquisition.
No automatic conversion of uncertain traits or claim of phylogenetic independence."""
import hashlib,io,json,re,zipfile,urllib.request
from pathlib import Path
from xml.etree import ElementTree as ET
import numpy as np
import pandas as pd
from builder_redundancy_v3_2 import get_frame,matrix,SCHEMES
from architecture_geographic_pools_v3_3 import product,groups,weight,selftest
from architecture_pool_attribution_v3_4 import conditional_reference,subgroup

OUT=Path("results/v3.7")
N=499
SEED=20261207
BASE="https://media.springernature.com/original/springer-static/esm/art%3A10.1186%2Fs12862-015-0365-6/MediaObjects/"
SOURCES={f"springer_m{i}":BASE+f"12862_2015_365_MOESM{i}_ESM.docx" for i in (2,3,4,5)}
SOURCES["dryad_trait_candidate"]="https://datadryad.org/downloads/file_stream/36221"
SOURCES["zenodo_metadata"]="https://zenodo.org/api/records/5205572"
NS={"w":"http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
def fetch(url):
    req=urllib.request.Request(url,headers={"User-Agent":"AECO academic source audit/3.7","Accept":"*/*"})
    with urllib.request.urlopen(req,timeout=35) as r:
        raw=r.read(15_000_001)
        if len(raw)>15_000_000:raise ValueError("download exceeds bound")
        return raw,r.geturl(),r.headers.get("Content-Type")
def docx_tables(raw):
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        root=ET.fromstring(z.read("word/document.xml"))
    def txt(el):return " ".join(t.text or "" for t in el.findall(".//w:t",NS)).strip()
    return [[[txt(c) for c in row.findall("./w:tc",NS)] for row in tb.findall("./w:tr",NS)] for tb in root.findall(".//w:tbl",NS)]
def sources():
    out={}
    for name,url in SOURCES.items():
        row={"url":url}
        try:
            raw,final,ctype=fetch(url)
            row.update(final_url=final,content_type=ctype,bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest())
            if name=="zenodo_metadata":
                j=json.loads(raw)
                row["files"]=[{"name":x.get("key"),"checksum":x.get("checksum"),"size":x.get("size"),"links":x.get("links")} for x in j.get("files",[])]
                row["status"]="metadata_recovered"
                # Do not assert presence or download a supplement unless the record lists it.
            else:
                tables=docx_tables(raw)
                row["tables"]=[{"rows":len(tb),"preview":tb[:4],
                     "candidate_species_rows":sum(bool(rr and re.match(r"^(Adenomera|Leptodactylus|Lithodytes)\s",rr[0])) for rr in tb)} for tb in tables]
                row["status"]="schema_recovered"
                # Preserve exact rows privately in the artifact for subsequent schema audit.
                # Do not assume publisher file number identifies a trait table.
                (OUT/f"{name}_tables.json").write_text(json.dumps(tables,ensure_ascii=False,indent=2)+"\n")
        except Exception as exc: row.update(status="unverified",error=repr(exc))
        out[name]=row
    (OUT/"source_acquisition.json").write_text(json.dumps(out,indent=2,ensure_ascii=False)+"\n")
    return out

def run(scale,t,M,d,ledger,old):
    g,A,_=matrix(t,d,scale)
    orig=t.built_n.to_numpy()>0
    assert set(ledger.species)==set(t.loc[(t.genus=="Leptodactylus") & (t.range_bin==2) & (t.built_n==1) & (t.total_n==1),"species"])
    portfolio=t.set_index("species").portfolio
    assert (ledger.historical_portfolio==ledger.species.map(portfolio)).all()
    # Membership derives from published de Sa 2014 species groups, not the outcome.
    mapping=ledger.set_index("species").source_group
    out={}
    for j,(case,known) in enumerate([
        ("original",np.ones(len(t),bool)),
        ("exclude_rhombophryne_japanese_pair",(~t.genus.eq("Rhombophryne")&~t.species.isin(["Rhacophorus arboreus","Rhacophorus schlegelii"])).to_numpy())]):
        n_known=np.asarray(A[:,known].sum(1)).ravel()
        b=orig&known
        n=np.asarray(A[:,b].sum(1)).ravel()
        keep=(n_known>=5)&(n>=2)
        G=g.loc[keep].reset_index(drop=True)
        X=np.ascontiguousarray(A[keep][:,b].T.toarray(),dtype=np.int64)
        B=M[b,1:].astype(np.int64)
        T=t[b].reset_index(drop=True).copy()
        T["target_species_group"]=T.species.map(mapping).fillna("not_refined")
        masks={"all":np.ones(len(G),bool),"coverage50":n_known[keep]/G.all_range_species.to_numpy()>=.5}
        W=np.column_stack([weight(m,G.block.to_numpy()) for m in masks.values()])
        obs=((X.T@B)>0).sum(1)@W
        base=groups(T,SCHEMES["genus_budget_fixed"])
        target=[q for q in base if set(T.species.iloc[q])==set(ledger.species)]
        assert len(target)==1
        # Only split the six-species parent; leave every other genus stratum unchanged.
        fine=groups(T,SCHEMES["genus_budget_fixed"]+["target_species_group"])
        assert len(fine)==len(base)+1
        geo=T.dominant_region.to_numpy()
        before=[z for q in base for z in subgroup(q,geo)]
        after=[z for q in fine for z in subgroup(q,geo)]
        calc=lambda ss:(1-product(X,B,ss)).sum(1)@W
        original=calc(base); original_geo=calc(before)
        refined=calc(fine); refined_geo=calc(after)
        prev=old["scales"][str(scale)][case]["references"]["genus_budget_fixed"]["subsets"]
        assert np.allclose(original,[prev[m]["parent_expected"] for m in masks],atol=1e-10,rtol=0)
        assert np.allclose(original_geo,[prev[m]["geography_expected"] for m in masks],atol=1e-10,rtol=0)
        v,var,var_real,split=conditional_reference(X,B,T,fine,"dominant_region",W,after,SEED+scale*10+j)
        report={"cells":len(G),"blocks":int(G.block.nunique()),"actual_variable_species":int(var_real),
                "random_variable_species_mean":float(var.mean()),"split_variable_strata":int(split),"subsets":{}}
        for k,m in enumerate(masks):
            a=v[:,k]
            report["subsets"][m]={"observed":float(obs[k]),"original_genus":float(original[k]),
              "original_genus_geo":float(original_geo[k]),"target_group_refined":float(refined[k]),
              "target_group_geo":float(refined_geo[k]),"geography_shift_before":float(original_geo[k]-original[k]),
              "geography_shift_after":float(refined_geo[k]-refined[k]),"reference_mean":float(a.mean()),
              "reference_sd":float(a.std(ddof=1)),"actual_minus_random":float(refined_geo[k]-a.mean()),
              "lower_reference_tail":float((1+sum(a<=refined_geo[k]+1e-12))/(N+1))}
        pd.DataFrame(v,columns=list(masks)).assign(variable_species=var).to_csv(OUT/f"{case}_{scale}_draws.csv",index=False)
        out[case]=report
    return out

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    selftest()
    audit=sources()
    t,M,d=get_frame()
    ledger=pd.read_csv("data/literature/influential_leptodactylus_evidence_v3.7.csv")
    assert ledger.species.is_unique and len(ledger)==6
    p=Path("scratch/v36/summary.json")
    assert hashlib.sha256(p.read_bytes()).hexdigest()=="ceffa6cf7a73a0ce3d58d4fb5de1d0775e2bf643ca40b9fa5966a38c1b178cdf"
    old=json.loads(p.read_text())
    report={"status":"targeted_lineage_diagnostic_and_source_schema_audit","n_random_partitions":N,
      "primary":"200 km original fixed frame: geographic refinement after conditioning six influential Leptodactylus species on published species groups; all other genus-budget strata unchanged",
      "source_status":{k:v["status"] for k,v in audit.items()},"scales":{},
      "limits":["Targeted post-hoc sensitivity; not a full phylogenetic null or independent replication.",
      "Historical portfolio retained even when primary observation not recovered; evidence tier does not impute absence.",
      "Source schema recovery does not imply validated data; file numbering in publisher and Dryad differs.",
      "No actual nest abundance, recipient or causal environmental evidence."]}
    for scale in (200,100):report["scales"][str(scale)]=run(scale,t,M,d,ledger,old)
    (OUT/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("LINEAGE_AUDIT_RESULT",json.dumps(report,allow_nan=False),flush=True)
if __name__=="__main__":main()
