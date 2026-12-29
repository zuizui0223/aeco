"""Frozen public acoustic records; exact taxonomy and same-survey detections only."""
from pathlib import Path
import csv, hashlib, io, json, math, urllib.request, zipfile, xml.etree.ElementTree as ET
from itertools import combinations
from collections import defaultdict, Counter
from datetime import date, datetime
from zoneinfo import ZoneInfo
import pandas as pd
from timezonefinder import TimezoneFinder
from null_utils import climate,site,token
OUT=Path('results/phenology_null'); OUT.mkdir(parents=True,exist_ok=True)
T=pd.read_csv('rain.csv').query('built_n>0'); T=T[~T.species.isin(pd.read_csv('results/fixed_pool/excluded.csv').species)]
assert len(T)==408
POOL=set(T.species); CAL=defaultdict(set); PAIR=Counter(); COVER=defaultdict(set); SPECIES=defaultdict(set); REPORT={}
def block(x,y): return f'{min(int((x+180)//30),11)}_{int((y+90)//20)}'
def fetch(url,sha=None):
    req=urllib.request.Request(url,headers={'User-Agent':'aeco-acoustic-breeding-study/1.0'})
    with urllib.request.urlopen(req,timeout=60) as r: b=r.read()
    got=hashlib.sha256(b).hexdigest()
    if sha and got!=sha: raise ValueError(f'hash drift {url}: {got} expected {sha}')
    return b,got
def add_event(source,b,m,e,species):
    COVER[source,b].add(e); SPECIES[source,b].update(species)
    for s in species: CAL[source,b,s].add(m)
    for a,c in combinations(sorted(species),2): PAIR[source,b,a,c]+=1

def frogid():
    url='https://dwca-exports.ala.org.au/dr14760.zip'; pin='5c00726dd60f3fe4b359e5b420b4e52dd5969b269fd8657f251602828de8c3a8'
    data,sha=fetch(url,pin); ns={'dwc':'http://rs.tdwg.org/dwc/text/'}; counts=Counter(); events={}; conflicts=set(); unmatched=Counter(); tf=TimezoneFinder(in_memory=True); cache={}
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        manifest=z.namelist()
        eml=[n for n in manifest if n.lower().endswith('eml.xml')]
        assert eml,'Source archive must contain EML metadata'
        root=ET.fromstring(z.read(eml[0]))
        titles=[x.text for x in root.iter() if x.tag.rsplit('}',1)[-1]=='title' and x.text]
        assert any('frogid' in x.lower().replace(' ','') for x in titles),titles
        core=ET.fromstring(z.read('meta.xml')).find('dwc:core',ns)
        fields={f.attrib['term'].rsplit('/',1)[-1].rsplit('#',1)[-1]:int(f.attrib['index']) for f in core.findall('dwc:field',ns)}
        req={'eventID','scientificName','eventDate','eventTime','decimalLatitude','decimalLongitude','coordinateUncertaintyInMeters'}; assert req<=fields.keys(),fields
        loc=core.find('dwc:files/dwc:location',ns).text.strip()
        sep=lambda k,d:bytes(core.attrib.get(k,d),'utf8').decode('unicode_escape')
        with z.open(loc) as raw:
            it=csv.reader(io.TextIOWrapper(raw,encoding=core.attrib.get('encoding','UTF-8')),delimiter=sep('fieldsTerminatedBy','\t'),quotechar=sep('fieldsEnclosedBy','"') or '"')
            for _ in range(int(core.attrib.get('ignoreHeaderLines',0))):next(it,None)
            for row in it:
                counts['raw_rows']+=1
                get=lambda k:row[fields[k]].strip() if k in fields and len(row)>fields[k] else ''
                sp=' '.join(get('scientificName').split()); eid=get('eventID')
                if sp not in POOL: unmatched[sp]+=1;continue
                counts['matched_rows']+=1
                try:
                    y,x,u=map(lambda k:float(get(k)),['decimalLatitude','decimalLongitude','coordinateUncertaintyInMeters'])
                    if not eid or not (-45<=y<=-9 and 110<=x<=155 and 0<=u<=1000):continue
                    d=date.fromisoformat(get('eventDate')[:10]); time=get('eventTime'); dt=datetime.fromisoformat((time if 'T' in time else f'{d.isoformat()}T{time}').replace('Z','+00:00'))
                    if dt.tzinfo is None:continue
                    # Same local date from true coordinate-derived time zone, cached on exact coords.
                    if (x,y) not in cache:cache[x,y]=tf.timezone_at(lng=x,lat=y)
                    tz=cache[x,y]
                    if tz is None:continue
                    day=dt.astimezone(ZoneInfo(tz)).date()
                except (ValueError,KeyError,TypeError):continue
                counts['qualified_rows']+=1
                # Exact equality within event for coordinates and local date; inconsistent events excluded.
                meta=(x,y,day.isoformat(),block(x,y),day.month)
                if eid not in events:events[eid]=(meta,set())
                if events[eid][0]!=meta:conflicts.add(eid);continue
                events[eid][1].add(sp)
    cells=defaultdict(list)
    for eid,(meta,spp) in events.items():
        if eid in conflicts:continue
        x,y,day,b,m=meta
        cells[b,site(x,y,.05)].append((m,spp,x,y))
    monthly=[];direct=[]; supports=[]
    for (b,cell),evs in sorted(cells.items()):
        mset=defaultdict(set); n=Counter(); both=Counter()
        for m,spp,x,y in evs:
            for sp in spp:mset[sp].add(m);n[sp]+=1
            for a,c in combinations(sorted(spp),2):both[a,c]+=1
        if len(mset)<2:continue
        sid=token(b,cell);x=-180+(cell[0]+.5)*.05;y=-90+(cell[1]+.5)*.05
        cv=climate(x,y)
        for a,c in combinations(sorted(mset),2):
            shared=len(mset[a]&mset[c]);common=both[a,c]
            row=[b,sid,a,c,shared,int(shared>0),common,cv,n[a],n[c],len(evs)]
            monthly.append(row);direct.append([*row[:5],int(common>0),*row[6:]])
        supports.append([b,sid,len(evs),len(mset),cv])
    cols=['block','site','species_a','species_b','shared_months','positive','same_event_n','rain_cv','calls_a','calls_b','site_events']
    pd.DataFrame(monthly,columns=cols).to_csv(OUT/'frog_month_edges.csv',index=False)
    pd.DataFrame(direct,columns=cols).to_csv(OUT/'frog_event_edges.csv',index=False)
    pd.DataFrame(supports,columns=['block','site','events','species','rain_cv']).to_csv(OUT/'frog_site_support.csv',index=False)
    REPORT['FrogID']={'url':url,'sha256':sha,'eml_titles':titles,'counts':dict(counts),'events_conflicted':len(conflicts),'candidate_site_pairs':len(monthly),'sites':len(supports),'matched_species':len({sp for b,ev in cells.items() for m,ss,x,y in ev for sp in ss})}
    (OUT/'frog_source.json').write_text(json.dumps(REPORT,indent=2))
    print(json.dumps(REPORT,indent=2),flush=True)
if __name__=='__main__':frogid()
