#!/usr/bin/env python3
"""Replay the V3.6 exploratory species contrast from the frozen V3.5 CSV."""
import argparse,hashlib,json,math,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
ZIP_SHA="622c1b67fcb4a34b7c593b5d9b72421c8e970d79b1f54d3eb15e05950002f4ba"
CSV_SHA="992512548d0224d941907bdb3a8620a1c1b4fc1935ffeb6b3837e7c9fca88b39"
N=9999
SEED=20261206

def contrast(d,cols,seed):
    blocks=[]
    for key,a in d.groupby(cols,sort=True):
        if a.burrow.nunique()!=2:continue
        x=a[["log2_annual_mm","seasonality_cv"]].to_numpy()
        y=a.burrow.to_numpy(dtype=bool)
        blocks.append((a.genus.iloc[0],str(key),a,x,y))
    if not blocks:return {"status":"no_mixed_strata","n_strata":0,"strata":[]}
    gc=pd.Series([g for g,*_ in blocks]).value_counts()
    ng=len(gc);rng=np.random.default_rng(seed);draws=np.zeros((N,2));obs=np.zeros(2)
    rows=[];nb=no=0;assignments=1;families=set()
    for g,key,a,x,y in blocks:
        n,k=len(y),int(y.sum());w=1/(ng*gc[g])
        eff=x[y].mean(0)-x[~y].mean(0);obs+=w*eff
        q=np.argsort(rng.random((N,n)),axis=1)[:,:k]
        b=x[q].sum(1)
        draws+=w*(b/k-(x.sum(0)-b)/(n-k))
        nb+=k;no+=n-k;assignments*=math.comb(n,k);families.update(a.family_as_used)
        rows.append({"stratum":key,"genus":g,"family":a.family_as_used.iloc[0],
          "burrow_n":k,"other_n":n-k,"burrow_minus_other_log2_annual":float(eff[0]),
          "burrow_minus_other_cv":float(eff[1]),"species":a.species.tolist()})
    ok=ng>=3 and len(families)>=2 and min(nb,no)>=5 and assignments>=100
    out={"status":"supported_descriptive_test" if ok else "limited_leverage_descriptive_only",
         "n_strata":len(blocks),"n_genera":ng,"n_families":len(families),"n_burrow":nb,
         "n_other":no,"possible_assignments":str(assignments),"strata":rows,"metrics":{}}
    for j,key in enumerate(["log2_annual_mm","seasonality_cv"]):
        v=draws[:,j];o=obs[j]
        lo=float((1+sum(v<=o+1e-12))/(N+1));hi=float((1+sum(v>=o-1e-12))/(N+1))
        out["metrics"][key]={"difference":float(o),"p_lower":lo,"p_upper":hi,
          "p_two_sided":min(1.,2*min(lo,hi)),"null_interval_95":np.quantile(v,[.025,.975]).tolist()}
    out["annual_geometric_mean_ratio"]=float(2**obs[0])
    return out

def main():
    p=argparse.ArgumentParser();p.add_argument("input");p.add_argument("out");a=p.parse_args()
    f=Path(a.input)
    if f.suffix==".zip":
        assert hashlib.sha256(f.read_bytes()).hexdigest()==ZIP_SHA
        with zipfile.ZipFile(f) as z:raw=z.read("species_rainfall.csv")
    else:raw=f.read_bytes()
    assert hashlib.sha256(raw).hexdigest()==CSV_SHA
    import io
    d=pd.read_csv(io.BytesIO(raw));assert d.species.is_unique and len(d)==1698
    q=d[d.portfolio.str.startswith("foam_") & ~d.portfolio.str.contains(";") & d.rain_supported].copy()
    assert (q.built_n==1).all() and (q.total_n==1).all()
    q["burrow"]=q.portfolio.eq("foam_burrow")
    q["log2_annual_mm"]=np.log2(q.annual_mm)
    assert np.isfinite(q[["log2_annual_mm","seasonality_cv"]]).all().all()
    base=["family_as_used","genus"]; geo=base+["dominant_region"]
    # The two exclusion analyses follow the initial contrast and literature warning.
    # Reuse the local run's RNG seeds; not independent tests.
    cases={"original":(q,SEED,SEED+1),
           "exclude_Rhombophryne":(q[q.genus.ne("Rhombophryne")],SEED+10,SEED+11),
           "exclude_Rhombophryne_and_Rhacophorus":(q[~q.genus.isin(["Rhombophryne","Rhacophorus"])],SEED+10,SEED+11)}
    report={"status":"exploratory_same_data_species_contrast","source_csv_sha256":CSV_SHA,
      "eligible_species":len(q),"placement_counts":q.portfolio.value_counts().to_dict(),
      "primary":"Burrow vs other single documented foam placements, equal-genus log2 annual rainfall difference; lower tail for dry hypothesis.",
      "secondary":"Seasonality, genus-region, post-hoc exclusions. No causal or independent validation.",
      "support_gate":"At least 3 mixed genera, 2 families, 5 species each class, 100 possible assignments; otherwise descriptive only.",
      "permutations":N,"seed":SEED,"cases":{}}
    for k,(x,s1,s2) in cases.items():
        report["cases"][k]={"genus":contrast(x,base,s1),"genus_region":contrast(x,geo,s2)}
    out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    (out/"species_contrast.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("SPECIES_CONTRAST_RESULT",json.dumps(report,allow_nan=False),flush=True)
if __name__=="__main__":main()
