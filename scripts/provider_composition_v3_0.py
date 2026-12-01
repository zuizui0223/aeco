#!/usr/bin/env python3
"""Replay macro provider composition diagnostics on the two frozen artifacts."""
import argparse,hashlib,io,json,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import pyproj
OLD="94d92276a11b5ab0542898d28fe40fc79084172143499a845cdd5b28669e5f16"
NEW="11c360032ddee28d4e62580c40ee8103e9f9e465a500b8a304676d73199bd876"
INV=pyproj.Transformer.from_crs(6933,4326,always_xy=True)
def archive(path,digest):
    b=Path(path).read_bytes()
    assert hashlib.sha256(b).hexdigest()==digest
    return zipfile.ZipFile(io.BytesIO(b))
def strata(d,richness,frac):
    g=d.groupby(["block",richness])[frac].agg(["size","min","max"])
    g=g[g["size"]>=2];delta=g["max"]-g["min"]
    return dict(strata=len(g),cells=int(g["size"].sum()),variable=int((delta>1e-12).sum()),
                ge20pp=int((delta>=.2-1e-12).sum()),zero_vs_positive=int(((g["min"]==0)&(g["max"]>0)).sum()),
                median_range=float(delta.median()))
def main(old,new):
    out={"all_provider":{},"host_family":{}}
    with archive(old,OLD) as z:
        for scale in (100,200):
            d=pd.read_csv(z.open(f"frog_grid_{scale}km.csv"))
            e="froth_potentially_exposed";r="known_traits_total"
            assert not d.duplicated(["ix","iy"]).any()
            d=d[d[r]>=5].copy()
            lon,lat=INV.transform((d.ix+.5)*scale*1000,(d.iy+.5)*scale*1000)
            d["block"]=np.floor((lon+180)/30).astype(int).astype(str)+"_"+np.floor((lat+90)/20).astype(int).astype(str)
            d["frac"]=d[e]/d[r]
            p=d.set_index(["ix","iy"]);pairs=[]
            for (i,j),a in p.iterrows():
                for k in ((i+1,j),(i,j+1)):
                    if k in p.index:
                        q=p.loc[k]
                        if a[r]==q[r]:pairs.append((abs(a[e]-q[e]),abs(a.frac-q.frac),(a[e]==0)!=(q[e]==0)))
            arr=np.array(pairs)
            out["all_provider"][str(scale)]={"cells":len(d),"exposed_present":int((d[e]>0).sum()),**strata(d,r,"frac"),
                "adjacent_equal_richness_pairs":len(arr),"pairs_variable":int((arr[:,0]>0).sum()),
                "pairs_ge20pp":int((arr[:,1]>=.2-1e-12).sum()),"pairs_zero_vs_positive":int(arr[:,2].sum()),
                "pair_median_absolute_difference_pp":100*float(np.median(arr[:,1]))}
    with archive(new,NEW) as z:
        d=pd.read_csv(z.open("frog_frame.csv"))
        assert len(d)==1135
        for name,mask in [("Asian_Caiusa",d.lon.between(55,155)&d.lat.between(-20,50)),("American_Gastrops",d.lon.between(-150,-30)&d.lat.between(-60,40))]:
            q=d[mask];h=name+"_host_known";e=name+"_host_strict_exposed";s=name+"_host_sheltered"
            a=q[q[h]>0].copy();a["fraction"]=a[e]/a[h]
            out["host_family"][name]={"domain_cells":len(q),"host_family_cells":len(a),"strict_exposed_present":int((a[e]>0).sum()),
                "sheltered_present":int((a[s]>0).sum()),"median_strict_fraction":float(a.fraction.median()),
                "richness_correlation":float(a[[h,e]].corr().iloc[0,1]),**strata(a,h,"fraction")}
    print(json.dumps(out,indent=2,allow_nan=False))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("old_zip");p.add_argument("new_zip");a=p.parse_args();main(a.old_zip,a.new_zip)
