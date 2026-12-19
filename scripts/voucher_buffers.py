from seasonal_sites import pool
from architecture_dwca_audit_v4_3_2 import v43,v431,ARCHIVE_SHA
from scipy.spatial import cKDTree
import csv
import pandas as pd
from concurrent.futures import ThreadPoolExecutor
import requests, zipfile, hashlib, json, re, shutil, rasterio
import numpy as np
from pathlib import Path
out=Path('results/buffers')
out.mkdir(parents=True,exist_ok=True)

def wetlands():
    meta=requests.get('https://api.figshare.com/v2/articles/28519994',timeout=45).json()
    files=meta['files']
    (out/'files.json').write_text(json.dumps(files,indent=2))
    print([f['name'] for f in files])
    f=next(f for f in files if 'ha' in f['name'].lower() and ('tif' in f['name'].lower() or 'tiff' in f['name'].lower()))
    h=hashlib.md5()
    with requests.get(f['download_url'],stream=True,timeout=180) as r, open('glwd.zip','wb') as w:
        r.raise_for_status()
        for b in r.iter_content(1048576):
            h.update(b)
            w.write(b)
    assert h.hexdigest()==f['computed_md5']=='c205523ad64a15d5ce266ee52eaab0a9'
V=pool[pool.voucher]
assert len(V)==113
species=set(V.i)|set(V.j)
t=pd.read_csv('rain.csv')
chunks=[]
v43.OUT=Path('scratch')
v43.OUT.mkdir(exist_ok=True)
v43.MAX_ARCHIVE=v431.SIZE
v43.prev.get_small=v431.guarded_get
with ThreadPoolExecutor(1) as executor:
    job=executor.submit(wetlands)
    path,src=v43.download()
    assert path and src['archive_sha256']==ARCHIVE_SHA,src.get('error')
    v43.filter_points(path,src,t[t.species.isin(species)],quoting=csv.QUOTE_NONE,skip_blank_lines=False,point_sink=chunks.append)
    path.unlink()
    job.result()
p=pd.concat(chunks).groupby(['species','Longitude','Latitude'],as_index=False).error.min()
coords=p[['Longitude','Latitude']].to_numpy()
x,y=np.radians(coords.T)
points=np.c_[np.cos(x)*np.cos(y),np.sin(x)*np.cos(y),np.sin(y)]
links={}
for radius in [1,5,10]:
    for quality in ['main','precise','aligned','precise_aligned']:
        sub=p[p.error.between(0,1000*radius)] if 'precise' in quality else p
        limit=radius if 'aligned' in quality else 10
        sets={s:g.index.to_numpy() for s,g in sub.groupby('species')}
        for i,j in zip(V.i,V.j):
            if i not in sets or j not in sets:continue
            a,b=sets[i],sets[j]
            def close(a,b):
                return a[cKDTree(points[b]).query(points[a])[0]<=2*np.sin(limit/12742)]
            u,v=close(a,b),close(b,a)
            if len(u):links[radius,quality,i,j]=(u,v)
        if quality=='main':assert sum(k[:2]==(radius,quality) for k in links)==113
used=np.unique(np.concatenate([a for pair in links.values() for a in pair]))
print('unique species locations',len(used))
# Spherical subpixel inclusion for 15 arc-second cells.
def masks(lon,lat):
    row,col=int((84-lat)*240),int((lon+180)*240)
    h,w=24,int(np.ceil(23/np.cos(np.radians(lat))))+1
    assert h<=row<33600-h and w<=col<86400-w
    ys,xs=np.ogrid[row-h:row+h+1,col-w:col+w+1]
    weights=np.zeros((3,2*h+1,2*w+1),dtype=np.float32)
    for dy in (.1,.3,.5,.7,.9):
        a=np.radians(84-(ys+dy)/240)
        b=np.radians(lat)
        for dx in (.1,.3,.5,.7,.9):
            delta=np.radians((xs+dx)/240-180-lon)
            hav=np.sin((a-b)/2)**2+np.cos(a)*np.cos(b)*np.sin(delta/2)**2
            for k,r in enumerate([1,5,10]):
                weights[k]+=hav<=np.sin(r/12742)**2
    return ((row-h,row+h+1),(col-w,col+w+1)),weights/25
cache={l:masks(*coords[l]) for l in sorted(set(map(tuple,coords[used])))}
lookup={l:np.where((coords==l).all(1))[0] for l in cache}
areas=np.zeros((len(p),3,8))
with zipfile.ZipFile('glwd.zip') as z:
    for k,code in enumerate([12,13,20,21,6,1,3,4]):
        name=next(n for n in z.namelist() if re.search(f'class_0?{code}_.*tif$',n,re.I) and '__MACOSX' not in n)
        print(name)
        with z.open(name) as raw, open('temp.tif','wb') as w:
            shutil.copyfileobj(raw,w)
        with rasterio.open('temp.tif') as src:
            assert np.allclose(src.bounds,[-180,-56,180,84]) and src.shape==(33600,86400)
            for l in sorted(cache,key=lambda l:-l[1]):
                win,weights=cache[l]
                a=src.read(1,window=win)
                if src.nodata is not None:a[a==src.nodata]=0
                assert a.min()>=0 and a.max()<=350
                areas[lookup[l],:,k]=(weights*a).sum((1,2))/10
assert np.all(np.diff(areas,axis=1)>=-0.001)
rows=[]
for (r,q,i,j),ends in links.items():
    sides=[]
    for ix in ends:
        a=areas[ix,[1,5,10].index(r)]
        ha=a.sum(1)
        wet=a[ha>0]
        def diversity(x):
            return 1-((x/x.sum(1,keepdims=True))**2).sum(1).mean() if len(x) else np.nan
        grouped=np.c_[wet[:,:2].sum(1),wet[:,2:4].sum(1),wet[:,4:].sum(1)]
        sides.append([len(ix),len(wet),ha.mean(),diversity(wet),diversity(grouped)])
    sides=np.asarray(sides)
    rows.append(dict(radius=r,quality=q,i=i,j=j,nmin=sides[:,0].min(),nmean=sides[:,0].mean(),wetmin=sides[:,1].min(),ha=sides[:,2].mean(),div8=sides[:,3].mean(),div3=sides[:,4].mean()))
pd.DataFrame(rows).to_csv(out/'exposures.csv',index=False)
