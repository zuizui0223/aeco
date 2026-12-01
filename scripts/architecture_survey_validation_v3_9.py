#!/usr/bin/env python3
"""V3.9: recover independent trait compilations and test a real survey matrix if its schema passes.
No site coordinates or raw occurrence rows written to public repo. No imputation of detailed architecture."""
import hashlib,io,json,re,zipfile,urllib.request,urllib.parse
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree as ET
import numpy as np
import pandas as pd

OUT=Path("results/v3.9")
SEED=20261209
N=999
MAX=25_000_000
OLE=bytes.fromhex("d0cf11e0a1b11ae1")
DRYAD={
 "silva2012":{"doi":"10.5061/dryad.6764jd6d","id":45925,"filename":"Data amphibian.xls"},
 "zamudio2016":{"doi":"10.5061/dryad.v67g3","id":48071,"filename":"Zamudioetal_FrogReproductionDataset_AmNat.xlsx"}}
NATURE={"ellepola2022":"PMC9001633","liedtke2022":"PMC9672123"}
BINOM=re.compile(r"^[A-Z][a-z]+ [a-z][a-z-]+$")
def sha(b):return hashlib.sha256(b).hexdigest()
def checked(path,h):
    b=Path(path).read_bytes();assert sha(b)==h,path
    return b
def fetch(url,max_bytes=MAX):
    req=urllib.request.Request(url,headers={"User-Agent":"AECO/3.9 (academic source audit)","Accept":"*/*"})
    with urllib.request.urlopen(req,timeout=30) as r:
        b=r.read(max_bytes+1)
        if len(b)>max_bytes:raise ValueError("size limit")
        return b,{"url":url,"final_url":r.geturl(),"bytes":len(b),"sha256":sha(b),"content_type":r.headers.get("Content-Type")}
def workbook(b,name):
    if b.startswith(OLE): engine="xlrd"
    elif zipfile.is_zipfile(io.BytesIO(b)):
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            assert "xl/workbook.xml" in z.namelist(),"not XLSX"
        engine="openpyxl"
    else:raise ValueError("not Excel bytes")
    with pd.ExcelFile(io.BytesIO(b),engine=engine) as f:
        sheets={s:pd.read_excel(f,sheet_name=s,header=None,dtype=object) for s in f.sheet_names}
    return sheets
def acquire_dryad(spec):
    attempts=[]
    urls=[f"https://datadryad.org/downloads/file_stream/{spec['id']}",
          f"https://datadryad.org/api/v2/files/{spec['id']}/download"]
    for url in urls:
        info={"url":url}
        try:
            raw,info=fetch(url)
            sheets=workbook(raw,spec["filename"])
            attempts.append(dict(info,status="recovered"))
            return sheets,{"status":"recovered","source":spec,"attempts":attempts,"sha256":sha(raw)}
        except Exception as e:attempts.append(dict(info,status="failed",error=repr(e)))
    # Only use a Zenodo mirror if its record DOI or related identifier exactly matches
    # the requested Dryad DOI and it contains the expected filename.
    url="https://zenodo.org/api/records?"+urllib.parse.urlencode({"q":f'doi:"{spec["doi"]}"',"size":10})
    info={"url":url}
    try:
        raw,info=fetch(url,3_000_000)
        hits=json.loads(raw)["hits"]["hits"]
        attempts.append(dict(info,status="metadata",hits=len(hits)))
        for h in hits:
            md=h.get("metadata",{})
            ids={str(h.get("doi","")).lower(),str(md.get("doi","")).lower()}
            ids|={str(x.get("identifier","")).lower() for x in md.get("related_identifiers",[])}
            if spec["doi"].lower() not in ids:continue
            for f in h.get("files",[]):
                if f.get("key")!=spec["filename"]:continue
                link=f.get("links",{}).get("self")
                if not link or not link.startswith("https://zenodo.org/"):continue
                raw,meta=fetch(link)
                if str(f.get("checksum","")).startswith("md5:"):
                    assert hashlib.md5(raw).hexdigest()==f["checksum"][4:]
                sheets=workbook(raw,spec["filename"])
                attempts.append(dict(meta,status="recovered_mirror",record=h.get("id")))
                return sheets,{"status":"recovered","source":spec,"attempts":attempts,"sha256":sha(raw)}
    except Exception as e:attempts.append(dict(info,status="failed",error=repr(e)))
    return None,{"status":"unrecovered","source":spec,"attempts":attempts}

def schema(sheets):
    return [{"sheet":name,"rows":int(d.shape[0]),"columns":int(d.shape[1]),
             "preview":d.iloc[:6,:12].fillna("").astype(str).values.tolist()} for name,d in sheets.items()]
def norm(x):
    if pd.isna(x):return ""
    return " ".join(str(x).replace("_"," ").split())
def binary(x):
    if pd.isna(x):return None
    s=str(x).strip()
    return 0 if s in {"0","0.0"} else (1 if s in {"1","1.0"} else None)
def parse_matrix(sheets,n_species=268,n_sites=27):
    # Require a single explicit, complete binary matrix in either orientation,
    # with unique full binomial species names and unique nonempty site identifiers.
    # Never infer zeros from blanks, choose a sheet using an effect, or guess synonyms.
    cand=[]
    for sheet,df in sheets.items():
        for trans,raw in [(False,df),(True,df.T)]:
            raw=raw.reset_index(drop=True);raw.columns=range(raw.shape[1])
            for c in range(raw.shape[1]):
                names=raw[c].map(norm)
                ii=np.flatnonzero(names.str.fullmatch(BINOM).to_numpy())
                if len(ii)!=n_species or names.iloc[ii].nunique()!=n_species:continue
                ss=names.iloc[ii].tolist()
                z=raw.iloc[ii].apply(lambda col:col.map(binary))
                possible=[j for j in raw.columns if j!=c and z[j].notna().all()]
                if len(possible)!=n_sites:continue
                V=z[possible].to_numpy(dtype=int)
                if not (V.sum(1)>0).all() or not (V.sum(0)>0).all():continue
                header=[]
                for hi in range(max(0,int(ii[0])-5),int(ii[0])):
                    h=[norm(raw.iat[hi,j]) for j in possible]
                    if all(h) and len(set(h))==n_sites:header.append(h)
                if not header:continue
                # Closest valid header above species rows, fixed without seeing outcomes.
                cand.append((sheet,trans,ss,header[-1],V))
    if len(cand)!=1:raise ValueError(f"expected one 268 x 27 matrix, found {len(cand)}")
    return cand[0]

def selftest():
    df=pd.DataFrame([["Species","Site A","Site B"],["Alpha beta",1,0],["Gamma delta",0,1],["Alpha theta",1,1]])
    _,_,s,h,V=parse_matrix({"toy":df},3,2)
    assert s==["Alpha beta","Gamma delta","Alpha theta"] and h==["Site A","Site B"]
    assert np.array_equal(V,[[1,0],[0,1],[1,1]])
    bad=df.copy();bad.iloc[1,1]=None
    try:parse_matrix({"toy":bad},3,2)
    except ValueError:pass
    else:raise AssertionError("missing incorrectly accepted")

def load_traits():
    raw=checked("scratch/v3.0_traits/nunes2021_traits.csv","dbf2eff9d9f4a476dcaef3c1a5c2f00e05859a93b14e582cde9e26630af0af43")
    t=pd.read_csv(io.BytesIO(raw),dtype=str,keep_default_na=False)
    t=t.loc[~t.species_as_used.duplicated(keep=False)].copy()
    t["species"]=t.species_as_used.map(norm)
    assert t.species.is_unique and len(t)==2010
    cross=json.loads(checked("scratch/v31/architecture_crosswalk.json","78517072b34af1e7fbaa1c0c0efe44dfeb872557a019cffb855e02a42af5e908"))
    labels=list(cross["categories"])
    mp={int(m):k for k,v in cross["categories"].items() for m in v}
    zero="no_documented_external_construction"
    def portfolio(row):
        if row.unusual_markers or not row.modes:return None
        return tuple(sorted({mp.get(int(m),zero) for m in row.modes.split(";") if m}))
    t["portfolio"]=[portfolio(r) for r in t.itertuples()]
    t=t[["species","family_as_used","portfolio"]]
    # Use all 12 exact source names from 2015, even if no historical range match.
    a=pd.read_csv(io.BytesIO(checked("scratch/v38/source_concordance.csv","b3796b693a632c9da9f55911b106cccbdea728bfcf2bec58f5b0df510a406638")))
    a=a[a.status=="candidate_new"]
    assert len(a)==12 and not set(a.species)&set(t.species)
    add=pd.DataFrame({"species":a.species,"family_as_used":"Leptodactylidae","portfolio":[(x,) for x in a.category_2015]})
    t=pd.concat([t,add],ignore_index=True)
    # Historical Rhombophryne labels and Japanese pair withheld, even on new sites.
    t=t[t.portfolio.notna()&~t.species.str.startswith("Rhombophryne ")&~t.species.isin(["Rhacophorus arboreus","Rhacophorus schlegelii"])].copy()
    assert t.species.is_unique
    assert all(set(x)<=(set(labels)|{zero}) for x in t.portfolio)
    t["built_n"]=[sum(x!=zero for x in p) for p in t.portfolio]
    t["total_n"]=t.portfolio.map(len)
    return t,labels

def analyze(sheets):
    sheet,trans,species,site_names,A=parse_matrix(sheets)
    t,labels=load_traits()
    t=t.set_index("species")
    known=np.array([s in t.index for s in species])
    matched=[s for s in species if s in t.index]
    T=t.loc[matched].reset_index()
    n=A.sum(0)
    nknown=A[known].sum(0)
    b=T.built_n.to_numpy()>0
    X=A[known][b]
    B=np.array([[int(x in p) for x in labels] for p in T.loc[b,"portfolio"]],dtype=int)
    nb=X.sum(0)
    eligible=(nknown>=5)&(nb>=2)
    coverage=nknown/n
    result={"status":"schema_and_join_verified","sheet":sheet,"transposed":trans,
       "species":len(species),"sites":len(site_names),"exact_trait_join":len(matched),
       "unmatched_species":[s for s in species if s not in t.index],
       "builders":int(b.sum()),"median_site_coverage":float(np.median(coverage)),
       "eligible_sites":int(eligible.sum()),"high_coverage_eligible_sites":int((eligible&(coverage>=.5)).sum())}
    if not eligible.any():
        result["status"]="insufficient_site_support";return result
    # Retain fixed complete survey incidence, every builder's category budget and
    # family, and approximate observed site prevalence (floor(log2 incidence)).
    # Restrict the permutation pool to species observed in the independent survey.
    T=T.loc[b].reset_index(drop=True)
    T["site_prevalence_bin"]=np.floor(np.log2(X.sum(1))).astype(int)
    cols=["family_as_used","site_prevalence_bin","built_n","total_n"]
    groups=[np.asarray(q) for q in T.groupby(cols,sort=True).indices.values()]
    var=[q for q in groups if len(np.unique(B[q],axis=0))>1]
    result["variable_strata"]=len(var)
    result["variable_builder_species"]=sum(len(q) for q in var)
    moved=np.concatenate(var) if var else np.array([],int)
    result["eligible_sites_with_variable_builder"]=int((eligible&(X[moved].sum(0)>0)).sum())
    obs=((X.T@B)>0).sum(1)
    masks={"all":eligible,"coverage50":eligible&(coverage>=.5)}
    masks={k:v for k,v in masks.items() if v.any()}
    draws=np.empty((N,len(masks)));cell_sum=np.zeros(len(site_names))
    rng=np.random.default_rng(SEED)
    for i in range(N):
        p=np.arange(len(T))
        for q in var:p[q]=rng.permutation(q)
        assert np.array_equal(T.built_n.to_numpy(),T.built_n.to_numpy()[p])
        assert np.array_equal(T.total_n.to_numpy(),T.total_n.to_numpy()[p])
        v=((X.T@B[p])>0).sum(1)
        cell_sum+=v
        draws[i]=[v[m].mean() for m in masks.values()]
    result["metrics"]={}
    for j,(k,m) in enumerate(masks.items()):
        v=draws[:,j];o=float(obs[m].mean())
        supported=int(m.sum())>=10 and len(var)>=2 and len(moved)>=10 and int((m&(X[moved].sum(0)>0)).sum())>=5 and v.std()>1e-12
        result["metrics"][k]={"status":"eligible" if supported else "limited_support_descriptive_only",
          "sites":int(m.sum()),"observed":o,"expected":float(v.mean()),"delta":float(o-v.mean()),
          "null_sd":float(v.std(ddof=1)),"lower_tail":float((1+sum(v<=o+1e-12))/(N+1))}
    # No coordinates or source site identifiers, only anonymized aggregate site metrics.
    pd.DataFrame({"site_index":np.arange(1,len(site_names)+1),"richness":n,"known":nknown,
       "coverage":coverage,"builders":nb,"eligible":eligible,"architecture_richness":obs,
       "expected":cell_sum/N}).to_csv(OUT/"survey_site_metrics.csv",index=False)
    pd.DataFrame(draws,columns=list(masks)).to_csv(OUT/"survey_null_draws.csv",index=False)
    return result

def nature_schema(pmc):
    info={"pmc":pmc,"status":"unrecovered"}
    # Europe PMC's OA archive contains exact supplement member names.
    # Report CSV/Excel schema; do not infer construction placement from coarse life-cycle categories.
    url=f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmc}/supplementaryFiles"
    try:
        raw,meta=fetch(url)
        info.update(meta)
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            info["members"]=[{"name":Path(x.filename).name,"bytes":x.file_size} for x in z.infolist()]
            tabs=[]
            for x in z.infolist():
                name=Path(x.filename).name
                if x.file_size>8_000_000 or not name.lower().endswith((".csv",".xlsx",".xls")):continue
                b=z.read(x)
                try:
                    if name.lower().endswith(".csv"):
                        d=pd.read_csv(io.BytesIO(b),header=None,dtype=str)
                        preview=schema({name:d})
                    else:preview=schema(workbook(b,name))
                    tabs.append({"name":name,"sha256":sha(b),"schema":preview})
                except Exception as e:tabs.append({"name":name,"error":repr(e)})
        info.update(status="schema_recovered",tables=tabs)
    except Exception as e:info["error"]=repr(e)
    return info

def main():
    OUT.mkdir(parents=True,exist_ok=True);selftest()
    report={"status":"independent_survey_and_source_acquisition",
      "sources":{},"survey":{"status":"not_executed"},
      "primary":"Silva 2012 27-site observed assemblage matrix, exact-name source trait join, equal-site mean architecture union richness among >=2 builders and >=5 trait-known species, 999 lower-tail label permutations within family x log2 observed site prevalence x category budgets",
      "limits":["Independent occupancy frame, not independent trait observations.",
       "No claim of actual nests present or local geographic effect without geographic covariates.",
       "Source access failures and schema ambiguities are not biological absences.",
       "Coarse external construction/foam presence tables are not equivalent to detailed placement states.",
       "Historical source workbook still unverified; source overlap and taxonomic coverage remain."]}
    for key,spec in DRYAD.items():
        sheets,info=acquire_dryad(spec)
        if sheets is not None:
            info["schema"]=schema(sheets)
            if key=="silva2012":
                try:report["survey"]=analyze(sheets)
                except ValueError as e:report["survey"]={"status":"schema_gate_failed","error":repr(e)}
        report["sources"][key]=info
    for key,pmc in NATURE.items():
        report["sources"][key]=nature_schema(pmc)
    (OUT/"summary.json").write_text(json.dumps(report,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
    print("SURVEY_RESULT",json.dumps({"sources":{k:v["status"] for k,v in report["sources"].items()},"survey":report["survey"]},allow_nan=False),flush=True)
if __name__=="__main__":main()
