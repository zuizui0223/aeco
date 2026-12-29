"""Retrieve bibliographic candidates, never treat retrieved abstracts as data."""
import csv, json, time, urllib.parse, urllib.request, re
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
OUT=Path('results/pond_niche'); OUT.mkdir(parents=True,exist_ok=True)
queries=[
 'anuran oviposition site selection microhabitat sympatric species',
 'frog egg clutch deposition habitat availability pond co-occurring species',
 'amphibian breeding microhabitat resource partitioning egg masses pond',
 'foam nest oviposition site selection sympatric frogs',
 'Leptodactylus Physalaemus nesting sites microhabitat breeding pond',
 'Rhacophorus Polypedates foam nests oviposition substrate pond',
 'Heleioporus Limnodynastes breeding nest microhabitat sympatric',
 'anuran egg deposition microhabitat random points available habitat',
 'anuros sítios de oviposição microhabitat ninhos espuma simpatria',
 'anuros sitios de oviposición microhábitat nidos espuma simpatría',
 'frog reproductive niche partitioning egg laying water body habitat selection',
 'amphibian egg mass microhabitat availability sympatric stream pools',
]
with open('inputs/species_axes.csv') as f: species=[r['species'] for r in csv.DictReader(f)]
pat=re.compile(r'\b(?:'+'|'.join(re.escape(s) for s in sorted(species,key=len,reverse=True))+r')\b',re.I)
def fetch(item):
    index,q=item
    url='https://api.crossref.org/works?'+urllib.parse.urlencode({'query.bibliographic':q,'rows':100,'filter':'type:journal-article','select':'DOI,title,author,published,abstract,URL,container-title'})
    for i in range(2):
        try:
            req=urllib.request.Request(url,headers={'User-Agent':'aeco-literature-discovery/1.0 (research bibliography)'})
            with urllib.request.urlopen(req,timeout=25) as f: items=json.load(f)['message']['items']
            return index,q,items,None
        except Exception as e: error=str(e); time.sleep(i+1)
    return index,q,[],error
allrows={}; audit=[]
for index,q,items,error in ThreadPoolExecutor(max_workers=3).map(fetch,enumerate(queries)):
    audit.append(dict(query=q,n_returned=len(items),error=error))
    for it in items:
        doi=it.get('DOI','').lower()
        if not doi: continue
        if doi in allrows: allrows[doi]['query_ids'].append(index+1); continue
        title=' '.join(it.get('title',[])); abstract=it.get('abstract','')
        hits=sorted(set(x.lower() for x in pat.findall(title+' '+abstract)))
        allrows[doi]=dict(doi=doi,title=title,year=it.get('published',{}).get('date-parts',[[None]])[0][0],url=it.get('URL'),journal=' '.join(it.get('container-title',[])),fixed_species_text_hits=hits,query_ids=[index+1],has_abstract=bool(abstract),status='UNSCREENED_METADATA_ONLY')
rows=sorted(allrows.values(),key=lambda r:(-len(r['fixed_species_text_hits']),-len(r['query_ids']),r['doi']))
with open(OUT/'discovery_candidates.jsonl','w') as f:
    for row in rows: f.write(json.dumps(row,ensure_ascii=False)+'\n')
summary=dict(source='Crossref',queries=audit,unique_doi_candidates=len(rows),candidates_with_fixed_species_text_hits=sum(bool(r['fixed_species_text_hits']) for r in rows),note='Bibliographic discovery only; no ecological inference or eligibility from metadata. Query results are ranked, not exhaustive.')
(OUT/'discovery_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n')
print(json.dumps(summary,ensure_ascii=False,indent=2))
