"""Run after displacement.py with the three local-input CSVs in local/."""
from displacement import pairs,center
import numpy as np
import pandas as pd
from pathlib import Path
from itertools import combinations
out=Path('results/local_breeding')
out.mkdir(exist_ok=True,parents=True)
d=pd.DataFrame(pairs())
d=d[d.clean & d.genus.isin(['Chiromantis','Leptodactylus','Physalaemus','Polypedates','Rhacophorus'])].copy()
assert len(d)==2749
c=pd.read_csv('local/calendar.csv',dtype=str,keep_default_na=False)
c=c[c.taxon.isin(set(d.i)|set(d.j))]
print('calendar',len(c),c.taxon.nunique(),c.study.nunique())
def months(s):
    return {i for v in s for i,x in enumerate(v) if x=='1'}
def jac(a,b):return len(a&b)/len(a|b)
cal=c.groupby('taxon').months.apply(months).to_dict()
d['time']=[jac(cal[i],cal[j]) if i in cal and j in cal else np.nan for i,j in zip(d.i,d.j)]
rows=[]
for key in ['municipality','coordinate']:
    for (study,site),z in c[(c.study!='')&(c[key]!='')].groupby(['study',key]):
        m=z.groupby('taxon').months.apply(months).to_dict()
        for i,j in combinations(sorted(m),2):
            if i.split()[0]==j.split()[0]:
                rows.append(dict(definition=key,study=study,site=site,i=i,j=j,local_time=jac(m[i],m[j])))
same=pd.DataFrame(rows,columns=['definition','study','site','i','j','local_time']).merge(d)
control=['space','size','phylo','rain','season','jaccard','effort']
def test(x,label,terms,controls):
    groups={k:z for k,z in x.groupby('genus') if len(z)>=6 and z.mismatch.nunique()>1}
    if not groups:return
    cols=terms+controls
    X=np.vstack([center(z,cols,'species')/np.sqrt(len(z)) for z in groups.values()])
    W=np.linalg.pinv(X)[:len(terms)].T
    if np.linalg.matrix_rank(X)<len(cols) or len(X)-sum(len(set(z.i)|set(z.j)) for z in groups.values())-len(cols)<5:
        print('insufficient rank',label);return
    rng=np.random.default_rng(50252)
    R=np.zeros((5000,len(terms)))
    exact=np.zeros((1,len(terms)))
    offset=0
    for k,z in groups.items():
        ids,code=np.unique(np.r_[z.i,z.j],return_inverse=True)
        a,b=code.reshape(2,-1)
        M=np.zeros((len(ids),len(ids)))
        M[a,b]=M[b,a]=z.mismatch
        w=W[offset:offset+len(z)]/np.sqrt(len(z))
        offset+=len(z)
        perm=np.argsort(rng.random((5000,len(ids))),axis=1)
        perm[0]=np.arange(len(ids))
        for l in range(0,5000,200):
            p=perm[l:l+200]
            R[l:l+200]+=M[p[:,a],p[:,b]]@w
        used=set()
        swaps=[]
        scores=(z[['phylo','rain','season']].rank(pct=True)**2).sum(axis=1).values
        for h in np.argsort(scores,kind='stable'):
            i,j=a[h],b[h]
            if i in used or j in used:continue
            used.update((i,j))
            if M[i,j]>0:swaps.append((i,j))
        p=np.tile(np.arange(len(ids)),(2**len(swaps),1))
        for bit,(i,j) in enumerate(swaps):
            take=(np.arange(len(p))>>bit)&1==1
            p[take,i],p[take,j]=j,i
        exact=(exact[:,None,:]+(M[p[:,a],p[:,b]]@w)[None,:,:]).reshape(-1,len(terms))
    assert np.allclose(exact[0],R[0])
    sub=pd.concat(groups.values())
    for j,t in enumerate(terms):
        results.append(dict(frame=label,term=t,genera=len(groups),species=len(set(sub.i)|set(sub.j)),pairs=len(sub),positive=int((sub[t]>0).sum()),beta=R[0,j],upper_genus=np.mean(R[:,j]>=R[0,j]-1e-12),states=len(exact),upper_matched=np.mean(exact[:,j]>=R[0,j]-1e-12),null_mean=exact[:,j].mean()))
results=[]
for frame in ['main','known']:
    q=pd.read_csv('local/'+frame+'.csv')
    x=d.merge(q,validate='one_to_one')
    x['effort']=abs(np.log(x.n_i/x.n_j))
    for km in [5,10,25,50]:
        x['near']=(x['a'+str(km)]>0).astype(int)
        x['share']=.5*(x['a'+str(km)]/x.n_i+x['b'+str(km)]/x.n_j)
        if km==10 and frame=='main':
            y=same.merge(x[['i','j','near','share']],how='left')
            y[['definition','study','site','i','j','local_time','mismatch','near','share']].to_csv(out/'local_calendars.csv',index=False)
            print(y.groupby('definition').agg({'study':'nunique','local_time':['size','mean','min'],'near':'sum','mismatch':'mean'}))
        for n in [1,3]:
            z=x[(x.n_i>=n)&(x.n_j>=n)].copy()
            if frame=='known' and (km!=10 or n!=1):continue
            for t in ['near','share']:
                label=f'{frame}_{km}km_n{n}_{t}'
                test(z,label,[t],control)
                if frame=='main' and km==10 and n==1:
                    test(z,label+'_without_map',[t],[a for a in control if a!='jaccard'])
                if frame=='main' and km==10:
                    u=z.dropna(subset=['time']).copy()
                    u['interaction']=u.time*u[t]
                    print(label,len(u),u[u.near==1].time.describe().to_dict())
                    test(u,label+'_calendar',[t,'time','interaction'],control)
r=pd.DataFrame(results)
r.to_csv(out/'tests.csv',index=False)
print(r.round(4).to_string(index=False))

# Same citation, municipality and genus. Reuse each permutation across all reports.
direct=[]
for subset in ['all','voucher10','omit_zero_sources']+['drop_'+s for s in sorted(y.study.unique())]:
    v=y[y.definition=='municipality'].copy()
    if subset=='voucher10':v=v[v.near==1].copy()
    if subset=='omit_zero_sources':v=v[~v.study.isin(v.loc[v.local_time==0,'study'])].copy()
    if subset.startswith('drop_'):v=v[v.study!=subset[5:]].copy()
    v['block']=v.study+'_'+v.site+'_'+v.genus
    v=v[v.groupby('block').local_time.transform('nunique')>1].reset_index(drop=True)
    w=1/np.sqrt(v.groupby('block').local_time.transform('size').values)
    B=pd.get_dummies(v.block,dtype=float).values
    ids,code=np.unique(np.r_[v.i,v.j],return_inverse=True)
    a,b=code.reshape(2,-1)
    S=np.eye(len(ids))[a]+np.eye(len(ids))[b]
    for mode in ['block','adjusted','species']:
        C=B
        if mode!='block':C=np.c_[C,v[control[:-1]].values]
        if mode=='species':C=np.c_[C,S]
        C=C*w[:,None]
        t=v.local_time.values*w
        r=t-C@np.linalg.lstsq(C,t,rcond=None)[0]
        if r@r<1e-9:continue
        h=r*w/(r@r)
        rng=np.random.default_rng(50253)
        ref=np.zeros(5000)
        for k,z in v.groupby('genus'):
            names=np.unique(np.r_[z.i,z.j])
            lut={s:i for i,s in enumerate(names)}
            m=np.zeros((len(names),len(names)))
            for row in d[d.i.isin(names)&d.j.isin(names)].itertuples():
                u,l=lut[row.i],lut[row.j]
                m[u,l]=m[l,u]=row.mismatch
            idx=np.argsort(rng.random((5000,len(names))),axis=1)
            idx[0]=np.arange(len(names))
            ref+=m[idx[:,z.i.map(lut).values],idx[:,z.j.map(lut).values]]@h[z.index]
        assert np.isclose(ref[0],v.mismatch@h)
        direct.append(dict(subset=subset,mode=mode,blocks=v.block.nunique(),species=len(ids),reports=len(v),pairs=v.groupby(['i','j']).ngroups,beta=ref[0],upper=np.mean(ref>=ref[0]-1e-12)))
print(pd.DataFrame(direct))
pd.DataFrame(direct).to_csv(out/'direct.csv',index=False)
