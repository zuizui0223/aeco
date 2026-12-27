"""Frozen public acoustic records; exact taxonomy and same-survey detections only."""
from pathlib import Path
import csv, hashlib, io, json, math, urllib.request, zipfile, xml.etree.ElementTree as ET
from itertools import combinations
from collections import defaultdict, Counter
from datetime import date, datetime
from zoneinfo import ZoneInfo
import pandas as pd
from timezonefinder import TimezoneFinder
OUT=Path('results/acoustic_seasonal'); OUT.mkdir(parents=True,exist_ok=True)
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
                    if not eid or not (-45<=y<=-9 and 110<=x<=155 and 0<=u<=5000):continue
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
    for eid,(meta,spp) in events.items():
        if eid not in conflicts:add_event('FrogID',meta[3],meta[4],eid,spp)
    REPORT['FrogID']={'url':url,'sha256':sha,'prior_sha256':'f5dd70ed07956e3e37de4fb04692b83a9d726eae2312767c9eda2dcbf61f759d','manifest':manifest,'eml_titles':titles,'counts':dict(counts),'events_conflicted':len(conflicts),'unmatched_names':dict(unmatched.most_common(300))}

def naamp():
    url='https://www.sciencebase.gov/catalog/item/583dc314e4b0d1899f9dea8d?format=json'
    pins={'Runs.csv':'ec6b314fe4cd8ec8c048a973e576c8810ea12b21c739c1140e3a12123c611730','Stops.csv':'28138cdaab43a56ecad8df3b523060c812edfad018c20c67b14581c569a84b0f','Counts.csv':'60a3f6bc29402cd81fb01155923baaa07bccd172bce8b94fe1051d3ae25e7086'}
    geom='https://www.sciencebase.gov/catalog/file/get/583dc314e4b0d1899f9dea8d?f=__disk__77%2F22%2F7e%2F77227ec46ac1c01592cd7d158d442cd8343a7536'
    rows=lambda b:csv.DictReader(io.StringIO(b.decode('utf-8-sig')))
    item=json.loads(fetch(url)[0]); raw={}; hashes={}
    for k,pin in pins.items():
        f=next(f for f in item['files'] if f['name']==k); raw[k],hashes[k]=fetch(f.get('downloadUri') or f.get('url') or f.get('uri'),pin)
    b,hashes['coordinates']=fetch(geom,'f71a87df9fc94e0d6c5d4466b4745c3bbaff874cbe7c28796b3f9eb44c2e6e83')
    coords=defaultdict(set)
    for r in rows(b):
        try:y,x=float(r['lat']),float(r['lon'])
        except (ValueError,TypeError):continue
        if 24<=y<=50 and -125<=x<=-66:coords[r['SiteID'].strip()].add((x,y))
    runs={}; stops={}; counts=Counter(); unmatched=Counter(); by=defaultdict(set); conflicts=set()
    for r in rows(raw['Runs.csv']):
        if r['UnifiedProtocol'].strip()!='1':continue
        d=None
        for fmt in ('%m/%d/%Y','%m/%d/%y','%Y-%m-%d','%Y/%m/%d'):
            try:d=datetime.strptime(r['SurveyDate'].strip(),fmt).date();break
            except ValueError:pass
        if d and 2001<=d.year<=2015:runs[r['RunID'].strip()]=d
    for r in rows(raw['Stops.csv']):
        k=(r['RunID'].strip(),r['StopNumber'].strip()); sid=r['SiteID'].strip()
        if k[0] not in runs or r['SkippedStop'].strip()!='0' or len(coords.get(sid,[]))!=1:continue
        x,y=next(iter(coords[sid])); m=(block(x,y),runs[k[0]].month,sid)
        if k in stops and stops[k]!=m:conflicts.add(k)
        stops[k]=m
    for r in rows(raw['Counts.csv']):
        counts['raw_rows']+=1
        k=(r['RunID'].strip(),r['StopNumber'].strip()); sp=' '.join(r['Species'].strip().split())
        if k not in stops or k in conflicts or r['CallingIndex'].strip() not in {'1','2','3'}:continue
        counts['positive_located']+=1
        if sp not in POOL:unmatched[sp]+=1;continue
        counts['matched_positive']+=1; by[k].add(sp)
    for k,spp in by.items():add_event('NAAMP',stops[k][0],stops[k][1],k,spp)
    REPORT['NAAMP']={'url':url,'doi':'10.5066/F7G44NG0','hashes':hashes,'counts':dict(counts),'unmatched_names':dict(unmatched.most_common(300))}

if __name__=='__main__':
    from concurrent.futures import ThreadPoolExecutor
    def run(fn):
        try:fn()
        except Exception as e:REPORT[fn.__name__]={'error':repr(e)};print(fn.__name__,repr(e),flush=True)
    with ThreadPoolExecutor(max_workers=2) as executor:list(executor.map(run,[frogid,naamp]))
    pd.DataFrame([(s,b,sp,m) for (s,b,sp),months in sorted(CAL.items()) for m in sorted(months)],columns=['source','block','species','month']).to_csv(OUT/'acoustic_calendar.csv',index=False)
    pd.DataFrame([(*k,n) for k,n in sorted(PAIR.items())],columns=['source','block','species_a','species_b','events']).to_csv(OUT/'acoustic_pairs.csv',index=False)
    pd.DataFrame([(s,b,len(ev),len(SPECIES[s,b])) for (s,b),ev in sorted(COVER.items())],columns=['source','block','events','species']).to_csv(OUT/'acoustic_coverage.csv',index=False)
    (OUT/'acoustic_source.json').write_text(json.dumps(REPORT,indent=2));print(json.dumps({k:{x:y for x,y in v.items() if x!='unmatched_names'} for k,v in REPORT.items()},indent=2),flush=True)
    assert CAL,'No qualified acoustic source records; no inference'
