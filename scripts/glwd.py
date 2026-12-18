import requests, zipfile, hashlib, json, re, shutil, rasterio
import numpy as np
from pathlib import Path
out=Path('results/glwd')
out.mkdir(parents=True,exist_ok=True)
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
with zipfile.ZipFile('glwd.zip') as z:
    (out/'members.txt').write_text('\n'.join(z.namelist()))
    for code in [12,13,20,21,6,1,3,4]:
        name=next(n for n in z.namelist() if re.search(f'class_0?{code}_.*tif
        print(name)
        with z.open(name) as raw, open('temp.tif','wb') as w:
            shutil.copyfileobj(raw,w)
        with rasterio.open('temp.tif') as src:
            print(src.bounds,src.shape,src.nodata)
            assert np.allclose(src.bounds,[-180,-56,180,84]) and src.shape==(33600,86400)
            result=np.zeros((280,720))
            for j in range(0,280,4):
                a=src.read(1,window=((120*j,120*j+480),(0,86400)))
                if src.nodata is not None:a[a==src.nodata]=0
                assert a.min()>=0 and a.max()<=350
                result[j:j+4]=a.reshape(4,120,720,120).sum(axis=(1,3))/10
            np.save(out/f'c{code}.npy',result)
,n,re.I) and '__MACOSX' not in n)
        print(name)
        with z.open(name) as raw, open('temp.tif','wb') as w:
            shutil.copyfileobj(raw,w)
        with rasterio.open('temp.tif') as src:
            print(src.bounds,src.shape,src.nodata)
            assert np.allclose(src.bounds,[-180,-56,180,84]) and src.shape==(33600,86400)
            result=np.zeros((280,720))
            for j in range(0,280,4):
                a=src.read(1,window=((120*j,120*j+480),(0,86400)))
                if src.nodata is not None:a[a==src.nodata]=0
                assert a.min()>=0 and a.max()<=300
                result[j:j+4]=a.reshape(4,120,720,120).sum(axis=(1,3))/10
            np.save(out/f'c{code}.npy',result)
