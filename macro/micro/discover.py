"""Bounded, reproducible bibliographic discovery; never auto-extract phenotype numbers."""
from pathlib import Path
import pandas as pd,urllib.request,urllib.parse,json,time,re,hashlib
P=Path('inputs/axes/species_axes.csv'); assert hashlib.sha256(P.read_bytes()).hexdigest()=='b7cf4431fea362ab1c07f25bc4d94ae4f27ce3422d2283d6c45d5c4024cef136'
species=pd.read_csv(P).species.tolist();assert len(species)==408
O=Path('results/micro_discovery');O.mkdir(parents=True,exist_ok=True)
queries=[]; candidates={}; audit=[]
terms='(oviposition OR spawning OR reproductive OR breeding OR clutch OR nest) AND (substrate OR microhabitat OR height OR depth OR pond OR pool OR burrow)'
# All species queried, batches of 8, limited to 2 cursor pages of 100 results.
for i in range(0,len(species),8):
 group=species[i:i+8]
 names=' OR '.join('TITLE_ABS:"'+s+'"' for s in group)
 queries.append(('EuropePMC',group,'('+names+') AND '+terms))
# Crossref catches natural history journals with sparse indexing; genus queries
# are discovery only; spelling variants intentionally retained for later taxonomic review.
genera=sorted(set(s.split()[0] for s in species)|{'Zhangixalus','Rohanixalus','Leptomantis','Taruga','Anstisia'})
for g in genera:
 queries.append(('Crossref',[g],g+' frog breeding oviposition nest microhabitat substrate height depth water'))
def fetch(base,params):
 url=base+'?'+urllib.parse.urlencode(params)
 for k in range(3):
  try:
   with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'aeco-literature-microhabitat/1.0 (research reproducibility)'}),timeout=35) as f:return json.load(f)
  except Exception as exc:
   if k==2:raise
   time.sleep(2**k*2)
def save(source,item,queryid):
 if source=='EuropePMC':
  title=item.get('title','');ab=item.get('abstractText','');doi=item.get('doi','');sid=str(item.get('source',''))+':'+str(item.get('id',''));url='https://europepmc.org/article/'+str(item.get('source',''))+'/'+str(item.get('id',''));year=item.get('pubYear')
 else:
  title=(item.get('title') or [''])[0];ab=item.get('abstract','');doi=item.get('DOI','');sid=doi;url=item.get('URL','');year=(item.get('published',{}).get('date-parts') or [[None]])[0][0]
 if not title or not sid:return
 key=doi.lower() if doi else sid
 txt=(title+' '+ab).lower();hits=[s for s in species if re.search(r'(?<![a-z])'+re.escape(s.lower())+r'(?![a-z])',txt)]
 record=candidates.setdefault(key,dict(doi=doi,title=title,year=year,url=url,exact_fixed_species_hits=[],query_ids=[],sources=[],status='UNSCREENED_METADATA_ONLY'))
 record['exact_fixed_species_hits']=sorted(set(record['exact_fixed_species_hits'])|set(hits));record['query_ids'].append(queryid);record['sources']=sorted(set(record['sources']+[source]))
for qi,(src,groups,query) in enumerate(queries):
 n=0;hits=None;error=None
 try:
  if src=='EuropePMC':
   cursor='*'
   for page in range(2):
    q=fetch('https://www.ebi.ac.uk/europepmc/webservices/rest/search',dict(query=query,resultType='core',format='json',pageSize=100,cursorMark=cursor));hits=q.get('hitCount');items=q.get('resultList',{}).get('result',[])
    for item in items:save(src,item,qi)
    n+=len(items);nxt=q.get('nextCursorMark')
    if not nxt or nxt==cursor or len(items)<100:break
    cursor=nxt;time.sleep(1)
  else:
   q=fetch('https://api.crossref.org/works',{'query.bibliographic':query,'rows':60,'select':'DOI,title,abstract,URL,published'});hits=q['message'].get('total-results');items=q['message']['items']
   for item in items:save(src,item,qi)
   n=len(items)
 except Exception as exc:error=str(exc)
 audit.append(dict(query_id=qi,source=src,targets=groups,query=query,hit_count=hits,returned=n,error=error));print(qi,src,n,error,flush=True)
 time.sleep(1.2)
 # Incremental checkpoint, partial result preserved on interruption by CI.
 (O/'query_audit.json').write_text(json.dumps(audit,indent=2))
 with (O/'candidates.jsonl').open('w') as f:
  for r in candidates.values():f.write(json.dumps(r,ensure_ascii=False)+'\n')
summary=dict(pool_n=len(species),queries_planned=len(queries),queries_attempted=len(audit),queries_ok=sum(x['error'] is None for x in audit),unique_candidates=len(candidates),exact_species_candidates=sum(bool(x['exact_fixed_species_hits']) for x in candidates.values()),exact_species_mentioned=len(set(s for x in candidates.values() for s in x['exact_fixed_species_hits'])),note='Ranked non-exhaustive metadata; no verified trait rows or ecological inference.')
(O/'summary.json').write_text(json.dumps(summary,indent=2));print(summary)
