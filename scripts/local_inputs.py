from architecture_dwca_audit_v4_3_2 import v43,v431,ARCHIVE_SHA
from forti_calendar_v2_0 import *
from itertools import combinations
from scipy.spatial import cKDTree
import csv
out=Path('results/local_inputs')
out.mkdir(parents=True,exist_ok=True)
t=pd.read_csv(next(Path('scratch/rain').rglob('species_rainfall.csv')))
t=t[t.genus.isin(['Chiromantis','Leptodactylus','Physalaemus','Polypedates','Rhacophorus']) & (t.built_n>0)]

raw,prov=acquire();assert prov["sha256"]=="472ac7f596b16d09559295c622fa4b17de735391ddc88fd5d08a24ef70d81430"
w=load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
it=w["literature"].iter_rows(values_only=True);h=list(next(it));d=pd.DataFrame(it,columns=[f"{v}_{i}" if h.count(v)>1 else v for i,v in enumerate(h)]);w.close()
assert len(d)==760 and set(MC+["citation","Link","family","species","checked name (FROST)","state","city_18","Latitude","Longitude"])<=set(d.columns)
d["taxon"]=d["checked name (FROST)"].map(norm)
d["orig_taxon"]=d.species.map(norm)
d["source_family"]=d.family.map(norm)
d["study"]=d.citation.map(token);d["link"]=d.Link.map(token)
d["state_norm"]=d.state.map(token);d["city_norm"]=d.city_18.map(token)
d["municipality"]=np.where((d.state_norm!="")&(d.city_norm!=""),d.state_norm+"|"+d.city_norm,"")
lat=d.Latitude.map(number);lon=d.Longitude.map(number)
d["coordinate"]= [f"{a:.4f}|{b:.4f}" if pd.notna(a) and pd.notna(b) and -35<=a<=6 and -75<=b<=-32 else "" for a,b in zip(lat,lon)]
rawm=d[MC].apply(pd.to_numeric,errors="coerce")
complete=rawm.notna().all(axis=1)&rawm.isin([0,1]).all(axis=1)

d=d.loc[complete&(rawm.sum(axis=1)>0)&d.taxon.isin(t.species)&(d.source_family==d.taxon.map(t.set_index('species').family_as_used))].copy()
d['months']=rawm.loc[d.index].astype(int).astype(str).agg(''.join,axis=1)
for col in ['study','municipality','coordinate']:
    d[col]=d[col].map(lambda x:hashed(x) if x else '')
d[['taxon','study','municipality','coordinate','months']].to_csv(out/'calendar.csv',index=False)
print('calendar',len(d),d.taxon.nunique(),flush=True)
v43.OUT=out
v43.MAX_ARCHIVE=v431.SIZE
v43.prev.get_small=v431.guarded_get
path,src=v43.download()
print(src.get('status'),src.get('error'),flush=True)
assert path and src['archive_sha256']==ARCHIVE_SHA
p,q,a=v43.filter_points(path,src,t,quoting=csv.QUOTE_NONE,skip_blank_lines=False)
path.unlink()
for key,df in [('main',p),('known',q)]:
    trees={}
    for sp,z in df.groupby('species'):
        x,y=np.radians(z[['Longitude','Latitude']].values.T)
        trees[sp]=cKDTree(np.c_[np.cos(x)*np.cos(y),np.sin(x)*np.cos(y),np.sin(y)])
    rows=[]
    for i,j in combinations(sorted(trees),2):
        if i.split()[0]!=j.split()[0]:continue
        a,b=trees[i],trees[j]
        r=dict(i=i,j=j,n_i=a.n,n_j=b.n)
        for km in [5,10,25,50]:
            radius=2*np.sin(km/12742)
            r['a'+str(km)]=int((b.query(a.data)[0]<=radius).sum())
            r['b'+str(km)]=int((a.query(b.data)[0]<=radius).sum())
        rows.append(r)
    pd.DataFrame(rows).to_csv(out/(key+'.csv'),index=False)
