from seasonal_sites import pool,D,lut,switches
import numpy as np,pandas as pd
z=pd.read_csv('buffers/exposures.csv').merge(pool,on=['i','j'])
results=pd.read_csv('tests/summary.csv')
for r in [1,5,10]:
    u=z[(z.radius==r)&(z.quality=='main')].dropna(subset=['div8'])
    X=np.c_[u.div8*10,pd.get_dummies(u.genus,dtype=float).values,np.log1p(u.ha),u[['phy','rain','cv','area','jac','lat']],np.log(u.nmean)]
    a,b=u.i.map(lut).values,u.j.map(lut).values
    W=np.linalg.pinv(X,rcond=1e-10)[0]
    ref=[]
    for start in range(0,65536,1024):
        p=np.tile(np.arange(len(lut)),(1024,1))
        for bit,(i,j) in enumerate(switches):
            k=(np.arange(start,start+1024)>>bit)&1==1
            p[k,i],p[k,j]=j,i
        ref.extend(D[p[:,a],p[:,b]]@W)
    obs=np.linalg.lstsq(X,u.site,rcond=1e-10)[0][0]
    q=results.query('frame=="main" and model=="base" and term=="div8" and radius==@r').iloc[0]
    print(r,obs,np.mean(np.array(ref)>=obs-1e-10),q.beta,q.upper)
    assert np.isclose(q.beta,obs) and np.isclose(q.upper,np.mean(np.array(ref)>=obs-1e-10))
