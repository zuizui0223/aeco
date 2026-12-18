"""Count the available direct temporal contrasts without treating repeats as independent."""
import pandas as pd
from pathlib import Path
p=Path('results/local_breeding')
d=pd.read_csv(p/'local_calendars.csv')
rows=[]
for k,x in d.groupby('definition'):
    for subset,z in [('all',x),('voucher10',x[x.near==1])]:
        for (study,site),g in z.groupby(['study','site']):
            rows.append(dict(definition=k,subset=subset,study=study,site=site,pairs=len(g),no_shared_month=sum(g.local_time==0),months_variable=g.local_time.nunique()>1,structures_variable=g.mismatch.nunique()>1,both_variable=g.local_time.nunique()>1 and g.mismatch.nunique()>1))
r=pd.DataFrame(rows)
if len(r):
    print(r.groupby(['definition','subset'])[['pairs','no_shared_month','both_variable']].sum())
r.to_csv(p/'support.csv',index=False)
