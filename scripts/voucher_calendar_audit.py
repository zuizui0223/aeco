from forti_calendar_v2_0 import acquire,load_workbook,MC,norm,number
import pandas as pd,io
from pathlib import Path
from collections import Counter
raw,p=acquire()
w=load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
it=w['literature'].iter_rows(values_only=True);h=list(next(it))
d=pd.DataFrame(it,columns=[f'{v}_{i}' if h.count(v)>1 else v for i,v in enumerate(h)])
w.close()
t=pd.read_csv('rain.csv').query('built_n>0')
t=t[~t.species.isin(pd.read_csv('results/fixed_pool/excluded.csv').species)]
d=d[d['checked name (FROST)'].map(norm).isin(t.species)].copy()
print('matches',len(d),d['checked name (FROST)'].nunique(),flush=True)
print('columns',d.columns.tolist(),flush=True)
print('coordinate types',d.Latitude.map(lambda x:type(x).__name__).value_counts().to_dict(),d.Longitude.map(lambda x:type(x).__name__).value_counts().to_dict(),flush=True)
print('sample format',[(str(a)[:80],str(b)[:80]) for a,b in d[['Latitude','Longitude']].dropna().head(15).itertuples(index=False,name=None)],flush=True)
m=d[MC].apply(pd.to_numeric,errors='coerce')
print('complete',int((m.isin([0,1]).all(1)&m.sum(1).gt(0)).sum()),'family_equal',int(d.family.map(norm).eq(d['checked name (FROST)'].map(norm).map(t.set_index('species').family_as_used)).sum()),flush=True)
print('coordinate parsed',int(d.Latitude.map(number).notna().sum()),int(d.Longitude.map(number).notna().sum()),flush=True)
out=Path('results/voucher_calendar_audit');out.mkdir(parents=True,exist_ok=True)
# City/state and format, no exact coordinates or record-level specimen data.
d['state']=d.state.map(norm)
d['city']=d.city_18.map(norm)
d['complete']=m.isin([0,1]).all(1)&m.sum(1).gt(0)
d['lat_parsed']=d.Latitude.map(number).notna()
d['lon_parsed']=d.Longitude.map(number).notna()
d.groupby(['state','city','complete','lat_parsed','lon_parsed'],dropna=False).size().rename('reports').reset_index().to_csv(out/'support.csv',index=False)
