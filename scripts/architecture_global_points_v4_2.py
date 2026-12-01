#!/usr/bin/env python3
"""V4.2: global curated locality-record diagnostic with an aligned range matrix.
Source acquisition can fail closed. Not a complete-survey or nest observation test."""
import hashlib,io,json,re,zipfile,urllib.parse,urllib.request
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from builder_redundancy_v3_2 import get_frame,SCHEMES,LABELS,TR,INV
from architecture_geographic_pools_v3_3 import product,groups,weight,selftest
from architecture_pool_attribution_v3_4 import conditional_reference,subgroup

OUT=Path("results/v4.2")
DOI="10.5061/dryad.hx3ffbgms"
MEMBER="data_KnowBR_format.csv"
USER_AGENT="AECO/4.2 academic source audit (github.com/zuizui0223/aeco)"
MAX_TRANSFER=100_000_000
N=1999
SEED=20261213

def get_small(url,cap=10_000_000):
    with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":USER_AGENT,"Accept":"*/*"}),timeout=35) as r:
        b=r.read(cap+1)
        if len(b)>cap:raise ValueError("size bound")
        return b,r.geturl()

class RemoteZip(io.RawIOBase):
    """Only accept actual HTTP partial-content responses; never stream full 1.25 GB."""
    def __init__(self,url):
        self.url=url;self.pos=0;self.used=0;self.cache=None;self.total=None;self.final_url=None
        self.etag=None
        self._fetch(0,0)
        assert 1_000_000<self.total<2_000_000_000
    def _fetch(self,start,end):
        if self.used+end-start+1>MAX_TRANSFER:raise ValueError("transfer budget exceeded")
        headers={"User-Agent":USER_AGENT,"Range":f"bytes={start}-{end}","Accept-Encoding":"identity"}
        if self.etag and not self.etag.startswith("W/"):headers["If-Match"]=self.etag
        with urllib.request.urlopen(urllib.request.Request(self.url,headers=headers),timeout=60) as r:
            if r.status!=206:raise ValueError(f"server did not return 206: {r.status}")
            m=re.fullmatch(r"bytes (\d+)-(\d+)/(\d+)",r.headers.get("Content-Range",""))
            if not m:raise ValueError("invalid Content-Range")
            a,b,n=map(int,m.groups())
            if a!=start or b!=end or (self.total is not None and n!=self.total):raise ValueError("inconsistent archive byte range")
            if self.total is None:
                self.total=n;self.etag=r.headers.get("ETag");self.final_url=r.geturl()
            elif self.etag and r.headers.get("ETag") and r.headers.get("ETag")!=self.etag:
                raise ValueError("archive ETag changed")
            raw=r.read(end-start+2)
            if len(raw)!=end-start+1:raise ValueError("short or oversized range")
        self.used+=len(raw)
        return raw
    def readable(self):return True
    def seekable(self):return True
    def tell(self):return self.pos
    def seek(self,offset,whence=0):
        p=offset if whence==0 else self.pos+offset if whence==1 else self.total+offset
        if p<0:raise ValueError("negative seek")
        self.pos=p;return p
    def read(self,n=-1):
        if self.pos>=self.total or n==0:return b""
        if n<0:n=self.total-self.pos
        n=min(n,self.total-self.pos)
        if self.cache is not None:
            a,b=self.cache
            if self.pos>=a and self.pos+n<=a+len(b):
                out=b[self.pos-a:self.pos-a+n];self.pos+=len(out);return out
        start=self.pos;end=min(self.total-1,start+max(n,262144)-1)
        raw=self._fetch(start,end);self.cache=(start,raw)
        self.pos+=n;return raw[:n]

def source_urls():
    urls=["https://datadryad.org/downloads/file_stream/3965636",
          "https://datadryad.org/api/v2/files/3965636/download",
          "https://api.datadryad.org/api/v2/files/3965636/download"]
    audit={}
    try:
        q="https://zenodo.org/api/records?"+urllib.parse.urlencode({"q":f'doi:"{DOI}"',"size":10})
        raw,final=get_small(q)
        hits=json.loads(raw)["hits"]["hits"]
        audit={"metadata_url":final,"hits":len(hits),"matching_mirrors":[]}
        for h in hits:
            m=h.get("metadata",{})
            ids={str(h.get("doi","")).lower(),str(m.get("doi","")).lower()}
            ids|={str(z.get("identifier","")).lower() for z in m.get("related_identifiers",[])}
            if DOI not in ids:continue
            for f in h.get("files",[]):
                if f.get("key")!="R_dryad.zip":continue
                link=f.get("links",{}).get("self")
                if not link or not link.startswith("https://zenodo.org/"):continue
                urls.append(link);audit["matching_mirrors"].append({"record":h.get("id"),"file":f.get("key"),"checksum":f.get("checksum"),"size":f.get("size")})
    except Exception as e:audit={"error":repr(e)}
    return list(dict.fromkeys(urls)),audit

def acquire():
    urls,mirror=source_urls()
    attempts=[]
    for u in urls:
        row={"url":u}
        try:
            f=RemoteZip(u)
            with zipfile.ZipFile(f) as z:
                candidates=[x for x in z.infolist() if Path(x.filename).name==MEMBER]
                row["candidate_members"]=[{"name":x.filename,"bytes":x.file_size,"compressed":x.compress_size} for x in candidates]
                if len(candidates)!=1:raise ValueError("expected exactly one published occurrence member")
                m=candidates[0]
                if m.file_size>150_000_000 or m.compress_size>70_000_000:raise ValueError("member exceeds safe transfer bound")
                raw=z.read(m) # ZipFile verifies member CRC
            row.update(status="member_recovered",final_url=f.final_url,archive_bytes=f.total,transfer_bytes=f.used,
                archive_etag=f.etag,member=m.filename,member_crc32=f"{m.CRC:08x}",
                member_sha256=hashlib.sha256(raw).hexdigest())
            attempts.append(row)
            return raw,{"status":"member_recovered","attempts":attempts,"mirror_search":mirror}
        except Exception as e:
            row.update(status="failed",error=repr(e));attempts.append(row)
    return None,{"status":"unrecovered","attempts":attempts,"mirror_search":mirror}

def biotime_metadata():
    # Separate feasibility census of actual assemblage time series. Do not download
    # records or sign registration/accept terms on behalf of the user.
    url="https://zenodo.org/api/records/15222193/files/biotime_v2_metadata_15April25.csv/content"
    expected="3daed71ed554888309f9f2443a847bea"
    try:
        raw,final=get_small(url)
        assert hashlib.md5(raw).hexdigest()==expected
        d=pd.read_csv(io.BytesIO(raw),dtype=str,keep_default_na=False)
        cols={x.lower().strip():x for x in d.columns}
        taxa=[c for c in d.columns if d[c].str.contains("amphib",case=False,regex=False).any() and "tax" in c.lower()]
        if not taxa:return {"status":"metadata_schema_only","rows":len(d),"columns":list(d.columns),"md5":expected}
        mask=np.logical_or.reduce([d[c].str.contains("amphib",case=False,regex=False).to_numpy() for c in taxa])
        idcols=[c for c in d.columns if c.lower().replace("_","")=="studyid"]
        keep=[c for c in d.columns if c in idcols or c.lower().strip() in {"realm","biome","climate","taxa","taxonomic_group","data_license","licence","license"}]
        return {"status":"metadata_recovered","url":final,"md5":expected,
            "rows":len(d),"amphibian_metadata_rows":int(mask.sum()),"taxon_columns":taxa,
            "study_id_columns":idcols,"study_count":int(d.loc[mask,idcols[0]].nunique()) if len(idcols)==1 else None,
            "public_schema":list(d.columns),"amphibian_study_metadata":d.loc[mask,keep].drop_duplicates().head(200).to_dict("records")}
    except Exception as e:return {"status":"unrecovered","url":url,"error":repr(e)}

def parse(raw):
    # README explicitly defines these four fields. If source count reconciliation
    # fails, do not silently pick another table or adjust the gate.
    d=pd.read_csv(io.BytesIO(raw),dtype={"Species":"string"})
    assert set(["Species","Longitude","Latitude","Counts"])<=set(d.columns)
    p=d[["Species","Longitude","Latitude","Counts"]].copy()
    p["species"]=p.Species.str.replace("_"," ",regex=False).str.strip().str.replace(r"\s+"," ",regex=True)
    assert p.species.notna().all() and p.species.ne("").all()
    for c in ("Longitude","Latitude","Counts"):p[c]=pd.to_numeric(p[c],errors="raise")
    assert np.isfinite(p[["Longitude","Latitude","Counts"]]).all().all()
    assert p.Longitude.between(-180,180).all() and p.Latitude.between(-90,90).all()
    assert (p.Counts>0).all() and np.allclose(p.Counts,np.rint(p.Counts),atol=0,rtol=0)
    assert not p.duplicated(["species","Longitude","Latitude"]).any(),"source aggregation differs from README"
    audit={"rows":len(p),"taxa":int(p.species.nunique()),"counts":int(p.Counts.sum()),
           "expected_published_taxa":4891,"expected_published_locality_year_records":246384}
    if audit["taxa"]!=4891 or audit["counts"]!=246384:
        return None,dict(audit,status="published_count_mismatch_review_required")
    return p,dict(audit,status="reconciled")

def grid(x,y,scale):
    a,b=TR.transform(np.asarray(x,float),np.asarray(y,float))
    return np.floor(a/(scale*1000)).astype(int),np.floor(b/(scale*1000)).astype(int)

def make_frame(p,t,M,d,scale,minimum_counts):
    good=(t.species.isin(set(p.species))&~t.genus.eq("Rhombophryne")&
          ~t.species.isin(["Rhacophorus arboreus","Rhacophorus schlegelii"]))
    T=t.loc[good].reset_index(drop=True).copy();B=M[good]
    q=p[p.species.isin(T.species)&p.Latitude.between(-86,86)].copy()
    # Point-derived dominant region on unique half-degree occupied cells; not weighted
    # by record density. Ties lexically broken. Region independent of the range map.
    q["cx"]=np.floor(q.Longitude*2).astype(int);q["cy"]=np.floor(q.Latitude*2).astype(int)
    native=q[["species","cx","cy"]].drop_duplicates()
    native["point_region"]=(np.floor((native.cx/2+.25+180)/60).astype(int).astype(str)+"_"+
                             np.floor((native.cy/2+.25+90)/30).astype(int).astype(str))
    dom=(native.groupby(["species","point_region"]).size().rename("n").reset_index()
        .sort_values(["species","n","point_region"],ascending=[True,False,True])
        .drop_duplicates("species").set_index("species").point_region)
    T["point_region"]=T.species.map(dom)
    # A taxon with only records outside the projection's valid latitude is not represented.
    good2=T.point_region.notna().to_numpy();T=T.loc[good2].reset_index(drop=True);B=B[good2]
    q=q[q.species.isin(T.species)].copy()
    q["ix"],q["iy"]=grid(q.Longitude,q.Latitude,scale)
    keys=["ix","iy"]
    support=q.groupby(keys).Counts.sum().rename("counts").to_frame()
    support=support.join(q[keys+["Longitude","Latitude"]].drop_duplicates().groupby(keys).size().rename("localities"))
    cells=support[(support.counts>=minimum_counts)&(support.localities>=10)].reset_index()
    cells=cells.sort_values(keys).reset_index(drop=True);cells["gi"]=np.arange(len(cells))
    r=d[d.species.isin(T.species)].copy()
    r["ix"],r["iy"]=grid(r.x,r.y,scale)
    def occupancy(a):
        a=a[keys+["species"]].drop_duplicates().merge(cells[keys+["gi"]],on=keys,validate="many_to_one")
        a=a.merge(T[["species"]].assign(si=np.arange(len(T))),on="species",validate="many_to_one")
        return csr_matrix((np.ones(len(a),int),(a.gi,a.si)),shape=(len(cells),len(T))).toarray()
    R=occupancy(r);P=occupancy(q)
    b=T.built_n.to_numpy()>0
    use=(R.sum(1)>=5)&(P.sum(1)>=5)&(R[:,b].sum(1)>=2)&(P[:,b].sum(1)>=2)
    cells=cells.loc[use].reset_index(drop=True);R=R[use];P=P[use]
    lon,lat=INV.transform((cells.ix+.5)*scale*1000,(cells.iy+.5)*scale*1000)
    cells["block"]=(np.floor((lon+180)/30).astype(int).astype(str)+"_"+np.floor((lat+90)/20).astype(int).astype(str))
    return cells,T,B,R,P

def run(p,t,M,d,scale,minimum_counts,region_key,seed,key):
    g,T,M,R,P=make_frame(p,t,M,d,scale,minimum_counts)
    if len(g)==0:return {"status":"no_common_eligible_cells"}
    b=T.built_n.to_numpy()>0;represented=(R.sum(0)+P.sum(0))>0
    keep=b&represented
    X=R[:,keep];Y=P[:,keep];B=M[keep,1:].astype(np.int64);T=T.loc[keep].reset_index(drop=True)
    n=len(g);w=weight(np.ones(n,bool),g.block.to_numpy())
    strata=groups(T,SCHEMES["budget_fixed"])
    var=[z for z in strata if len(np.unique(B[z],axis=0))>1]
    movable=np.concatenate(var) if var else np.array([],int)
    touched=(X[:,movable].sum(1)>0)&(Y[:,movable].sum(1)>0)
    support=n>=30 and g.block.nunique()>=10 and len(var)>=2 and len(movable)>=10 and g.loc[touched,"block"].nunique()>=5
    C=np.ascontiguousarray(np.concatenate([X.T,Y.T],axis=1),dtype=np.int64)
    W=np.zeros((2*n,2));W[:n,0]=w;W[n:,1]=w
    actual=[z for a in strata for z in subgroup(a,T[region_key].to_numpy())]
    before=(1-product(C,B,strata)).sum(1)@W
    after=(1-product(C,B,actual)).sum(1)@W
    ref,varcount,realvar,splits=conditional_reference(C,B,T,strata,region_key,W,actual,seed)
    ref=np.column_stack([ref,ref[:,0]-ref[:,1]])
    before=np.r_[before,before[0]-before[1]];after=np.r_[after,after[0]-after[1]]
    def triple(v):return np.column_stack([v,v[:,0]-v[:,1]])
    obs=triple(np.column_stack([((X@B)>0).sum(1),((Y@B)>0).sum(1)]))
    o=w@obs
    rng=np.random.default_rng(seed+100);draws=np.empty((N,3))
    for i in range(N):
        ix=np.arange(len(T))
        for z in var:ix[z]=rng.permutation(z)
        assert np.array_equal(T.built_n.to_numpy(),T.built_n.to_numpy()[ix])
        assert np.array_equal(T.total_n.to_numpy(),T.total_n.to_numpy()[ix])
        v=triple(np.column_stack([((X@B[ix])>0).sum(1),((Y@B[ix])>0).sum(1)]))
        draws[i]=w@v
    means=draws.mean(0)
    assert np.allclose(means,before,atol=1e-7+6*draws.std(0,ddof=1)/np.sqrt(N),rtol=0)
    labs=["range","points","range_minus_points"]
    report={"cells":n,"blocks":int(g.block.nunique()),"minimum_point_counts":minimum_counts,"region_definition":region_key,
       "shared_trait_taxa":len(keep),"represented_trait_taxa":int(represented.sum()),"builder_taxa":len(T),
       "variable_strata":len(var),"variable_builders":len(movable),"touched_blocks":int(g.loc[touched,"block"].nunique()),
       "geo_split_variable_strata":int(splits),"geo_variable_species":int(realvar),"geo_random_variable_species_mean":float(varcount.mean()),
       "median_range_known":float(np.median(R.sum(1))),"median_point_known":float(np.median(P.sum(1))),
       "median_incidence_jaccard":float(np.median((R&P).sum(1)/(R|P).sum(1))),
       "minimum_support":bool(support),"label_null":{},"geo_reference":{}}
    for j,k in enumerate(labs):
        v=draws[:,j];a=ref[:,j]
        report["label_null"][k]={"observed":float(o[j]),"expected":float(v.mean()),"delta":float(o[j]-v.mean()),"null_sd":float(v.std(ddof=1)),
          "lower_tail":float((1+sum(v<=o[j]+1e-12))/(N+1)),"upper_tail":float((1+sum(v>=o[j]-1e-12))/(N+1))}
        report["geo_reference"][k]={"parent_exact":float(before[j]),"refined_exact":float(after[j]),"reference_mean":float(a.mean()),
          "actual_minus_random":float(after[j]-a.mean()),"reference_sd":float(a.std(ddof=1)),
          "lower_reference_tail":float((1+sum(a<=after[j]+1e-12))/(len(a)+1)),
          "status":"eligible" if support and splits>=2 and realvar>=10 and a.std(ddof=1)>1e-12 else "limited_support_descriptive_only"}
    pd.DataFrame(draws,columns=labs).to_csv(OUT/f"{key}_label_draws.csv",index=False)
    pd.DataFrame(ref,columns=labs).assign(variable_species=varcount).to_csv(OUT/f"{key}_geo_draws.csv",index=False)
    # Coarse counts only; no point coordinates, record IDs or exact locations.
    pd.DataFrame({"cell_index":np.arange(n),"coarse_block":g.block,"point_counts":g.counts,"point_localities":g.localities,
       "range_known":R.sum(1),"point_known":P.sum(1),"range_types":obs[:,0],"point_types":obs[:,1]}).to_csv(OUT/f"{key}_cell_metrics.csv",index=False)
    return report

def main():
    OUT.mkdir(parents=True,exist_ok=True);selftest()
    raw,audit=acquire()
    report={"status":"global_point_source_feasibility","occurrence_source":audit,"biotime_metadata":biotime_metadata(),
       "primary":"200 km, >=50 independent locality-year counts and >=10 unique recorded localities among shared trait taxa; point-derived dominant geographic region, exact block-weighted point richness expectation vs 499 size-matched subdivisions",
       "label_permutations":N,"seed":SEED,"results":{},
       "limits":["Published curated voucher localities, not standardized assemblage surveys or observed nesting structures.",
         "Do not infer biological absence from unrecorded taxa or treat map cells as ground truth.",
         "Range-bin conditioning and trait table shared with earlier work; point-derived geography is independently calculated, not independent trait evidence.",
         "Sampling/completeness gates are support thresholds, not completeness or detection correction.",
         "No raw occurrence records or coordinates redistributed. Cite original data and GBIF DOI; noncommercial academic research."]}
    if raw is not None:
        try:p,check=parse(raw);report["schema_audit"]=check
        except Exception as e:p=None;report["schema_audit"]={"status":"schema_gate_failed","error":repr(e)}
        if p is not None:
            t,M,d=get_frame()
            for i,(scale,count,geo) in enumerate([(200,50,"point_region"),(100,50,"point_region"),(200,100,"point_region"),(200,50,"dominant_region")]):
                key=f"{scale}km_{count}counts_{geo}"
                report["results"][key]=run(p,t,M,d,scale,count,geo,SEED+i,key)
                print("FINISHED",key,flush=True)
            report["status"]="global_point_diagnostic_executed"
    (OUT/"summary.json").write_text(json.dumps(report,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
    print("GLOBAL_POINT_STATUS",json.dumps({"status":report["status"],"source":audit["status"],"schema":report.get("schema_audit"),"biotime":report["biotime_metadata"]["status"],"results":report["results"]},allow_nan=False),flush=True)
if __name__=="__main__":main()
