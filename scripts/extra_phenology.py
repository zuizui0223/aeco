"""Acquire published Brazilian reproductive-activity records; keep evidence sources separate."""
from pathlib import Path
from collections import defaultdict,Counter
from itertools import combinations
import datetime as dt,io,hashlib,json,re,urllib.request
import numpy as np,pandas as pd
from openpyxl import load_workbook
from forti_audit_v1_9 import acquire
from forti_analysis_v1_9 import parsed_date,marker,get_sheet,norm
from null_utils import climate,site,token
OUT=Path('results/phenology_expansion');OUT.mkdir(exist_ok=True,parents=True)
t=pd.read_csv('rain.csv').query('built_n>0');t=t[~t.species.isin(pd.read_csv('results/fixed_pool/excluded.csv').species)]
assert len(t)==408
families=t.set_index('species').family_as_used.to_dict()
MC="jan feb mar apr may jun jul aug sep oct nov dec".split()
COLUMNS=['block','site','species_a','species_b','shared_months','positive','same_event_n','rain_cv','calls_a','calls_b','site_events']
def block(x,y):return f'{min(int((x+180)//30),11)}_{int((y+90)//20)}'
def hashed(k):return hashlib.sha256(str(k).encode()).hexdigest()[:16]
def write(name,rows):pd.DataFrame(rows,columns=COLUMNS).to_csv(OUT/f'{name}_edges.csv',index=False)
# Reuse audited DMS parser (source direction retained).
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
    return (-1 if a[0]<0 or direction in ('S','W','O') else 1)*(abs(a[0])+sum(v/60**i for i,v in enumerate(a[1:],1)))
def graph(events,source,cvmap,blocks):
    # Events: site, observed date, set of species per actual observation or recording.
    month=[];yearmonth=[];direct=[];S=[]
    for sid,ev in events.items():
        m=defaultdict(set);ym=defaultdict(set);n=Counter();co=Counter()
        for date,ss in ev:
            for sp in ss:m[sp].add(date.month);ym[sp].add((date.year,date.month));n[sp]+=1
            for a,c in combinations(sorted(ss),2):co[a,c]+=1
        if len(n)<2:continue
        for a,c in combinations(sorted(n),2):
            shared=len(m[a]&m[c]);shared_y=len(ym[a]&ym[c])
            base=[blocks[sid],sid,a,c,shared,int(shared>0),co[a,c],cvmap[sid],n[a],n[c],len(ev)]
            month.append(base);yearmonth.append([*base[:4],shared_y,int(shared_y>0),*base[6:]]);direct.append([*base[:5],int(co[a,c]>0),*base[6:]])
        S.append(dict(site=sid,block=blocks[sid],source=source,events=len(ev),species=len(n),rain_cv=cvmap[sid]))
    write(source+'_month',month);write(source+'_yearmonth',yearmonth)
    if source=='anuraset':write(source+'_event',direct)
    return dict(sites=len(S),events=sum(len(e) for e in events.values()),species=len({v for e in events.values() for _,ss in e for v in ss}),month_edges=len(month),yearmonth_edges=len(yearmonth),same_recording_edges=sum(r[5] for r in direct)),S
def forti():
    raw,prov=acquire();assert prov['sha256']=='472ac7f596b16d09559295c622fa4b17de735391ddc88fd5d08a24ef70d81430'
    w=load_workbook(io.BytesIO(raw),read_only=True,data_only=True);d=get_sheet(w,'inaturalist');l=get_sheet(w,'literature');w.close()
    assert len(d)==8478 and len(l)==760
    am=defaultdict(list);cv={};blocks={};count=Counter()
    for r in d.to_dict('records'):
        sp=norm(r['species']);date,_=parsed_date(r['MDY'])
        if sp not in families or norm(r['family'])!=families[sp]:continue
        count['matched']+=1
        if date is None or not dt.date(2010,1,1)<=date<=dt.date(2021,4,28):continue
        if not any(marker(r[k])==1 for k in ['airsac','vocalisation','amplexus']):continue
        count['adult_cue']+=1
        x,y=coord(r['long']),coord(r['lat'])
        if x is None or y is None or not(-75<=x<=-32 and -35<=y<=6):continue
        count['plausible_coordinate']+=1
        k=site(x,y,.05);sid=hashed(('forti',k));am[sid].append((date,{sp}));blocks[sid]=block(x,y);cv[sid]=climate(-180+(k[0]+.5)*.05,-90+(k[1]+.5)*.05)
    f,support=graph(am,'forti_observation',cv,blocks)
    # Same study and same reported coordinate; no cross-study union or city-only approximation.
    cal=defaultdict(lambda:defaultdict(set));meta={};count_l=Counter()
    for r in l.to_dict('records'):
        sp=norm(r['checked name (FROST)']);c=norm(r['citation'])
        if sp not in families or norm(r['family'])!=families[sp] or not c:continue
        x,y=coord(r['Longitude']),coord(r['Latitude'])
        if x is None or y is None or not(-75<=x<=-32 and -35<=y<=6):continue
        v=pd.to_numeric(pd.Series([r[k] for k in MC]),errors='coerce')
        if not v.isin([0,1]).all() or not v.sum():continue
        sid=hashed(('forti_lit',c,round(x,4),round(y,4))); meta[sid]=(block(x,y),climate(x,y))
        cal[sid][sp].update(i+1 for i,z in enumerate(v) if z==1);count_l['qualified_rows']+=1
    rows=[]
    for sid,spm in cal.items():
        b,cv=meta[sid]
        for a,c in combinations(sorted(spm),2):
            shared=len(spm[a]&spm[c]);rows.append([b,sid,a,c,shared,int(shared>0),0,cv,len(spm[a]),len(spm[c]),np.nan])
    write('forti_literature_month',rows)
    pd.DataFrame(support).to_csv(OUT/'forti_observation_support.csv',index=False)
    return dict(provenance=prov,observation_counts=dict(count),observation=f,literature_counts=dict(count_l),literature_sites=len({r[1] for r in rows}),literature_edges=len(rows),literature_positive=sum(r[5] for r in rows))
# Published code table, exact species binomials only; omit unmapped entries, no infer by code prefix.
NAMES="""Rhinella icterica;Rhinella ornata;Rhinella scitula;Ameerega picta;Boana albopunctata;Boana albomarginata;Boana bischoffi;Boana faber;Boana leptolineata;Boana lundii;Boana prasina;Boana raniceps;Dendropsophus cruzi;Dendropsophus elegans;Dendropsophus minutus;Dendropsophus nahdereri;Dendropsophus nanus;Pithecopus azureus;Phyllomedusa distincta;Phyllomedusa sauvagii;Scinax alter;Scinax fuscomarginatus;Scinax fuscovarius;Scinax nasicus;Scinax perereca;Scinax rizibilis;Sphaenorhynchus surdus;Adenomera diptyx;Adenomera marmorata;Leptodactylus elenae;Leptodactylus flavopictus;Leptodactylus fuscus;Leptodactylus labyrinthicus;Leptodactylus latrans;Leptodactylus notoaktites;Leptodactylus podicipinus;Physalaemus albonotatus;Physalaemus cuvieri;Physalaemus marmoratus;Physalaemus nattereri;Elachistocleis bicolor;Elachistocleis matogrosso""".split(';')
CODE={''.join(a[:3] for a in s.split()).upper():s for s in NAMES}
# The published code for fuscovarius disambiguates the shared SCIFUS prefix.
CODE['SCIFUV']='Scinax fuscovarius';CODE['SCIFUS']='Scinax fuscomarginatus'
CODE['BOAALB']='Boana albopunctata';CODE['BOAALM']='Boana albomarginata'
assert len(CODE)==42
def anuraset():
    url='https://zenodo.org/records/8056090/files/weak_labels.csv?download=1'
    with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'aeco-research/1.0'}),timeout=60) as r:raw=r.read(1_000_000)
    assert hashlib.md5(raw).hexdigest()=='3806a76cc7e6d6b9186a5c7bef442723'
    d=pd.read_csv(io.BytesIO(raw));print('AnuraSet header',list(d),flush=True)
    # Species codes and filename columns determined by actual header, filename parsing strict.
    headers={c:c.upper().removeprefix('SPECIES_') for c in d if c.upper().startswith('SPECIES_')}
    assert set(headers.values())==set(CODE),(set(headers.values())-set(CODE),set(CODE)-set(headers.values()))
    cmap={c:CODE[k] for c,k in headers.items() if CODE[k] in families}
    assert cmap,'No species columns matched; check schema'
    fname=next(c for c in d if d[c].astype(str).str.contains(r'INCT\d+_\d{8}_\d{6}').any())
    ev=defaultdict(list);cv={};blocks={};seen=set();positive=0
    for r in d.to_dict('records'):
        s=re.search(r'(INCT\d+)_(\d{8})_(\d{6})',str(r[fname]))
        if not s:continue
        key=s.group(0);assert key not in seen;seen.add(key)
        date=dt.datetime.strptime(s[2],'%Y%m%d').date();sid=s[1];species=set()
        for c,sp in cmap.items():
            v=pd.to_numeric(r[c],errors='coerce')
            if pd.notna(v):
                assert v in [0,1,2,3],(c,v)
                if v>0:species.add(sp)
        ev[sid].append((date,species));positive+=bool(species);cv[sid]=np.nan
        # Four independently monitored sites; actual numeric coordinates unavailable.
        blocks[sid]=sid
    a,support=graph(ev,'anuraset',cv,blocks);pd.DataFrame(support).to_csv(OUT/'anuraset_support.csv',index=False)
    return dict(url=url,sha256=hashlib.sha256(raw).hexdigest(),records=len(d),parsed_recordings=len(seen),positive_matched_recordings=positive,mapped_codes=cmap,unmapped_headers=[c for c,k in headers.items() if k not in CODE],**a)
result={}
for fn in [forti,anuraset]:
    try:result[fn.__name__]=fn()
    except Exception as e:result[fn.__name__]={'error':repr(e)}
    print(fn.__name__,json.dumps(result[fn.__name__]),flush=True)
(OUT/'source.json').write_text(json.dumps(result,indent=2))
assert any('error' not in v for v in result.values()),result
