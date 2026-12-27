from pathlib import Path
import numpy as np
import pandas as pd
from hashlib import sha256
OUT=Path('results/phenology_null'); OUT.mkdir(exist_ok=True,parents=True)
cl=pd.read_csv('inputs/native_rainfall_cells.csv').dropna(subset=['rain_month_cv'])
assert cl.groupby(['gpcp_lon','gpcp_lat']).rain_month_cv.nunique().max()==1
RAIN=cl.drop_duplicates(['gpcp_lon','gpcp_lat']).set_index(['gpcp_lon','gpcp_lat']).rain_month_cv.to_dict()
def climate(x,y):
    return RAIN.get((np.floor((x%360)/2.5)*2.5+1.25,np.floor((y+90)/2.5)*2.5-90+1.25),np.nan)
def site(x,y,scale):
    return (int(np.floor((x+180)/scale)),int(np.floor((y+90)/scale)))
def token(b,site):return sha256(f'{b}:{site[0]}:{site[1]}'.encode()).hexdigest()[:16]
