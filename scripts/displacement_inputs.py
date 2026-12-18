from pathlib import Path
import hashlib, urllib.request, json
import pandas as pd
from global_range_v1_4 import read_ranges
from Bio import Phylo

out = Path('results/displacement')
out.mkdir(parents=True, exist_ok=True)
p = next(Path('scratch/rain').rglob('species_rainfall.csv'))
assert hashlib.sha256(p.read_bytes()).hexdigest() == '992512548d0224d941907bdb3a8620a1c1b4fc1935ffeb6b3837e7c9fca88b39'
t = pd.read_csv(p)
t = t[(t.built_n>0) & t.rain_supported]
d,_ = read_ranges()
d[d.species.isin(t.species)].to_csv(out/'cells.csv.gz',index=False)
url = 'https://storage.googleapis.com/data.vertlife.org/trees/download/amph_shl_new_Consensus_7238.tre'
raw = urllib.request.urlopen(url,timeout=60).read()
path = out/'consensus.tre'
path.write_bytes(raw)
tree = Phylo.read(path,'nexus' if b'#NEXUS' in raw[:100].upper() else 'newick')
tips = {x.name.strip("'").replace('_',' '):x for x in tree.get_terminals()}
assert len(tips)==len(tree.get_terminals())
meta = dict(url=url,sha256=hashlib.sha256(raw).hexdigest(),tips=len(tips),builders=len(t),matched=sum(sp in tips for sp in t.species))
(out/'tree.json').write_text(json.dumps(meta,indent=2))
print(meta)
