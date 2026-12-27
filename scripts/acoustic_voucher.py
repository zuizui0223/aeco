"""Recover voucher coordinates and region-specific positive breeding months."""
from pathlib import Path
import csv,json,io,zipfile,re
from collections import Counter,defaultdict
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from architecture_dwca_audit_v4_3_2 import v43,v431,ARCHIVE_SHA
from forti_calendar_v2_0 import acquire,load_workbook,MC,norm,number
out=Path('results/acoustic_seasonal')
out.mkdir(exist_ok=True,parents=True)
t=pd.read_csv('rain.csv').query('built_n>0')
excluded=pd.read_csv('results/fixed_pool/excluded.csv').species
t=t[~t.species.isin(excluded)]
assert len(t)==408
families=t.set_index('species').family_as_used
calendar=defaultdict(set)
def block(x,y):
    return f'{min(int((x+180)//30),11)}_{int((y+90)//20)}'
raw,prov=acquire()
assert prov['sha256']=='472ac7f596b16d09559295c622fa4b17de735391ddc88fd5d08a24ef70d81430'
w=load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
it=w['literature'].iter_rows(values_only=True)
h=list(next(it))
d=pd.DataFrame(it,columns=[f'{v}_{i}' if h.count(v)>1 else v for i,v in enumerate(h)])
w.close()
assert len(d)==760
def coord(v):
    if pd.isna(v):return None
    s=str(v).strip().upper().replace(',','.')
    directions=re.findall(r'[NSEWO]',s)
    if len(directions)>1:return None
    direction=directions[0] if directions else ''
    s=re.sub(r'[NSEWO]','',s).strip()
    if not re.fullmatch(r"[+\-\d.\s°º'’‘\"”″′]+",s):return None
    parts=re.findall(r'[+-]?\d+(?:\.\d+)?',s)
    if not 1<=len(parts)<=3:return None
    a=list(map(float,parts))
    if len(a)>1 and (not direction or any(not 0<=x<60 for x in a[1:])):return None
    if direction and a[0]<0 and direction in 'NE':return None
    sign=-1 if a[0]<0 or direction in ('S','W','O') else 1
    return sign*(abs(a[0])+sum(v/60**i for i,v in enumerate(a[1:],1)))
assert np.isclose(coord("22° 30’ 31’’ S"),-22-30/60-31/3600)
assert np.isclose(coord("-20.08333°"),-20.08333)
assert coord("20°29’66”S") is None
forti_rows=0
for _,r in d.iterrows():
    sp=norm(r['checked name (FROST)'])
    if sp not in families or norm(r.family)!=families[sp]:continue
    x,y=coord(r.Longitude),coord(r.Latitude)
    if x is None or y is None or not (-75<=x<=-32 and -35<=y<=6):continue
    months=pd.to_numeric(r[MC],errors='coerce')
    if not months.isin([0,1]).all() or not months.sum():continue
    calendar[block(x,y),sp].update(i+1 for i,v in enumerate(months) if v==1)
    forti_rows+=1
forti_keys=len(calendar)
audio=pd.read_csv(out/'acoustic_calendar.csv')
for r in audio.itertuples():
    calendar[r.block,r.species].add(int(r.month))
assert len(calendar)>=forti_keys
v43.OUT=out
v43.MAX_ARCHIVE=v431.SIZE
v43.prev.get_small=v431.guarded_get
path,receipt=v43.download()
assert path and receipt['archive_sha256']==ARCHIVE_SHA,receipt
counts=Counter();parts=[];evidence=Counter()
# Exact positive terms only, no general collection month interpreted as breeding.
positive={'breeding','reproductive','in breeding condition','amplexus','amplectant',
          'gravid','ovigerous','egg laying','oviposition','spawning','calling','advertisement calling','in amplexus','breeding adult','actively breeding','egg-laying','oviposition observed'}
with zipfile.ZipFile(path) as z:
    member=receipt['member']
    with z.open(member) as stream:
        header=stream.readline().decode('utf-8-sig').rstrip('\r\n').split('\t')
    lower={h.lower():h for h in header}
    required=v43.FIELDS+['month']
    assert set(k.lower() for k in required)<=lower.keys()
    optional=[k for k in ['reproductiveCondition','behavior'] if k.lower() in lower]
    fields={lower[k.lower()]:k for k in required+optional}
    for chunk in pd.read_csv(z.open(member),sep='\t',usecols=list(fields),dtype=str,
                   keep_default_na=False,encoding='utf-8-sig',chunksize=100000,
                   quoting=csv.QUOTE_NONE,skip_blank_lines=False):
        q=chunk.rename(columns=fields)
        counts['raw']+=len(q)
        q['species']=q.species.str.replace('_',' ',regex=False).str.strip().str.replace(r'\s+',' ',regex=True)
        q=q[q.order.str.casefold().eq('anura')&q.basisOfRecord.str.upper().eq('PRESERVED_SPECIMEN')
            &q.occurrenceStatus.str.upper().eq('PRESENT')&q.species.isin(families.index)]
        q=q[q.family.str.strip().eq(q.species.map(families))]
        for k in ['year','month','decimalLatitude','decimalLongitude','coordinateUncertaintyInMeters']:
            q[k]=pd.to_numeric(q[k],errors='coerce')
        y,x=q.decimalLatitude,q.decimalLongitude
        q=q[q.year.between(1800,2024)&q.year.eq(np.floor(q.year))&q.month.between(1,12)
            &q.month.eq(np.floor(q.month))&y.between(-86,86)&x.between(-180,180)&~((x==0)&(y==0))]
        q=q[~q.issue.str.upper().str.split(r'[;,|\s]+').map(lambda x:bool(set(x)&v43.BAD_ISSUES))]
        lic=q.license.str.lower().str.strip().str.rstrip('/')
        q=q[lic.str.fullmatch(r'(?:https?://creativecommons\.org/(?:licenses/(?:by|by-nc)/4\.0|publicdomain/zero/1\.0)|cc[_ -]?(?:by[_ -]?nc|by|0)[_ -]?(?:4\.0|1\.0)?)')|lic.isin(['cc0_1_0','cc_by_4_0','cc_by_nc_4_0'])]
        counts['qualified_dated']+=len(q)
        q=q[q.coordinateUncertaintyInMeters.between(0,5000)].copy()
        counts['precision_5km']+=len(q)
        if not len(q):continue
        q['block']=[block(x,y) for x,y in zip(q.decimalLongitude,q.decimalLatitude)]
        breeding=np.zeros(len(q),bool)
        for k in optional:
            a=q[k].str.strip().str.casefold()
            match=a.isin(positive)
            evidence.update(a[match])
            breeding|=match.to_numpy()
        for b,sp,m in q.loc[breeding,['block','species','month']].itertuples(index=False,name=None):
            calendar[b,sp].add(int(m))
        counts['explicit_breeding_rows']+=int(breeding.sum())
        parts.append(q[['block','species','decimalLongitude','decimalLatitude','year','month','coordinateUncertaintyInMeters']])
assert counts['raw']==v43.EXPECTED_ROWS
path.unlink()
points=pd.concat(parts,ignore_index=True).drop_duplicates()
points['month']=points.month.astype(int)
# Use unique species-coordinate-month records for proximity, not multiple museum copies.
points=points.sort_values('coordinateUncertaintyInMeters').drop_duplicates(['block','species','decimalLongitude','decimalLatitude','month'])
support=[];pairs=[]
def xyz(frame):
    x,y=np.radians(frame[['decimalLongitude','decimalLatitude']].to_numpy().T)
    return np.c_[np.cos(x)*np.cos(y),np.sin(x)*np.cos(y),np.sin(y)]
radius=2*np.sin(10/12742)
def near(a,b):
    if not len(a) or not len(b):return False
    xa,xb=xyz(a),xyz(b)
    ea=a.coordinateUncertaintyInMeters.to_numpy()/1000
    eb=b.coordinateUncertaintyInMeters.to_numpy()/1000
    treeb=cKDTree(xb)
    for i,js in enumerate(treeb.query_ball_point(xa,radius)):
        if len(js):
            distance=12742*np.arcsin(np.minimum(1,np.linalg.norm(xb[js]-xa[i],axis=1)/2))
            if np.any(distance+ea[i]+eb[js]<=10+1e-9):return True
    return False
for b,q in points.groupby('block'):
    groups={s:z for s,z in q.groupby('species')}
    support.append([b,len(q),len(groups),sum(bool(calendar.get((b,s))) for s in groups)])
    trees={s:cKDTree(xyz(z)) for s,z in groups.items()}
    for a,c in combinations(sorted(groups),2):
        if not (trees[c].query(trees[a].data)[0]<=radius).any() or not near(groups[a],groups[c]):continue
        ca,cc=calendar.get((b,a),set()),calendar.get((b,c),set())
        shared=ca&cc
        known=bool(ca and cc)
        hit=[m for m in shared if near(groups[a][groups[a].month==m],groups[c][groups[c].month==m])]
        pairs.append([b,a,c,known,len(shared),len(hit)])
pd.DataFrame(support,columns=['block','voucher_locality_months','voucher_species','calendar_species']).to_csv(out/'coverage.csv',index=False)
pd.DataFrame(pairs,columns=['block','species_a','species_b','both_calendar','shared_months','near_shared_months']).to_csv(out/'pairs.csv',index=False)
report=dict(source=receipt,counts=dict(counts),explicit_terms=dict(evidence),optional_fields=optional,
    acoustic_calendar_rows=len(audio),forti_rows=forti_rows,forti_region_species=forti_keys,combined_region_species=len(calendar),
    voucher_species=int(points.species.nunique()),unique_location_months=len(points))
(out/'source.json').write_text(json.dumps(report,indent=2))
print(json.dumps(report),flush=True)

