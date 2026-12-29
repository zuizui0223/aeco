"""Fixed-pool FrogID calling overlap x GLWD landscape, not egg deposition.
Exact deterministic 0.05-degree grid tokens from phenology_frog.py.
Only aggregate 0.5-degree GLWD predictors; no coordinate output.
"""
from pathlib import Path
from hashlib import sha256
import json
import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import lsmr
D=Path('inputs/axes'); W=Path('inputs/glwd'); O=Path('results/hydro_context'); O.mkdir(parents=True,exist_ok=True)
assert sha256((D/'species_axes.csv').read_bytes()).hexdigest()=='b7cf4431fea362ab1c07f25bc4d94ae4f27ce3422d2283d6c45d5c4024cef136'
p=pd.read_csv(D/'species_axes.csv'); assert len(p)==p.species.nunique()==408
P=p.set_index('species').portfolio.to_dict()
codes=[1,3,4,6,12,13,20,21]
A=np.stack([np.load(W/f'c{k}.npy') for k in codes],axis=-1)
assert A.shape==(280,720,8) and np.isfinite(A).all() and A.min()>=0
frames={n:pd.read_csv(D/f'frog_{n}_all.csv') for n in ['month','event']}
assert frames['month'][['block','site','species_a','species_b']].equals(frames['event'][['block','site','species_a','species_b']])
targets=set(zip(frames['month'].block,frames['month'].site)); matched={}
for i in range(5799,6702):
    x=-180+(i+.5)*.05
    for j in range(899,1622):
        y=-90+(j+.5)*.05
        b=f'{min(int((x+180)//30),11)}_{int((y+90)//20)}'
        tok=sha256(f'{b}:{i}:{j}'.encode()).hexdigest()[:16]
        if (b,tok) not in targets:continue
        r=int(np.floor((84-y)*2)); c=int(np.floor((x+180)*2))
        north=84-r*.5; south=north-.5
        cellha=6371**2*np.deg2rad(.5)*(np.sin(np.deg2rad(north))-np.sin(np.deg2rad(south)))*100
        vals=A[r,c]/cellha*100
        permanent=vals[[0,1,3]].sum(); seasonal=vals[4:].sum(); river=vals[2]; total=vals.sum()
        matched[b,tok]=dict(grid=f'{r}:{c}',density=np.log1p(total),season_balance=np.log1p(seasonal)-np.log1p(permanent),river=np.log1p(river),seasonal_pct=seasonal,permanent_pct=permanent,river_pct=river,wet_pct=total)
assert set(matched)==targets,(len(matched),len(targets))
M=pd.DataFrame.from_dict(matched,orient='index');M.index=pd.MultiIndex.from_tuples(M.index,names=['block','site']);M=M.reset_index()
# Never export the reconstructed coordinates or grid identifiers.
summary={'pool':408,'matched_sites':len(M),'glwd_grids':M.grid.nunique(),'zero_selected_water_sites':int((M.wet_pct==0).sum()),'water_percentiles':M[['wet_pct','seasonal_pct','permanent_pct','river_pct']].quantile([0,.25,.5,.75,1]).to_dict(),'classes':codes,'resolution_degrees':.5,'data_type':'landscape proxy, not observed egg sites; small stream class absent'}
(O/'coverage.json').write_text(json.dumps(summary,indent=2))
def prune(d,groups):
    while len(d):
        keep=np.ones(len(d),bool)
        for g in groups:keep &= d[g].map(d[g].value_counts()).to_numpy()>1
        if keep.all():break
        d=d.loc[keep].copy()
    return d
def absorb(a,q,groups):
    n=len(q); cs=[]; off=0
    for g in groups:
        c=pd.factorize(q[g],sort=True)[0];cs.extend(c+off);off+=c.max()+1
    F=coo_matrix((np.ones(len(cs)),(np.tile(np.arange(n),len(groups)),cs)),shape=(n,off)).tocsr()
    R=[]
    for y in a.T:
        fit=lsmr(F,y,atol=1e-12,btol=1e-12,maxiter=10000);v=y-F@fit[0]
        assert np.max(np.abs(F.T@v))<1e-6
        R.append(v)
    return np.column_stack(R)
def fit(d,kind,terms):
    groups=['pair','site_key'] if kind=='pair_site' else ['pair','block']
    q=prune(d,groups)
    if len(q)<10:return []
    X={}
    for t in terms:
        X['same_x_'+t]=q.same*q[t]; X['phy_x_'+t]=q.phy*q[t]
        if kind=='pair_block':X[t]=q[t]
    X['calls_low']=np.log1p(np.minimum(q.calls_a,q.calls_b));X['calls_high']=np.log1p(np.maximum(q.calls_a,q.calls_b))
    if kind=='pair_block':X['events']=np.log1p(q.site_events)
    R=absorb(np.column_stack([q.positive,*X.values()]),q,groups);y=R[:,0];x=R[:,1:];active=np.linalg.norm(x,axis=0)>1e-8
    keys=np.array(list(X))[active].tolist(); x=x[:,active]
    if np.linalg.matrix_rank(x)<x.shape[1]:return []
    b=np.linalg.lstsq(x,y,rcond=None)[0];e=y-x@b
    out=[]
    for k,t in enumerate(keys):
        if not t.startswith('same_x_'):continue
        v=np.delete(x,k,axis=1); z=x[:,k]-v@np.linalg.lstsq(v,x[:,k],rcond=None)[0]; den=z@z
        if den<1e-10:continue
        info=pd.DataFrame({'block':q.block.to_numpy(),'pair':q.pair.to_numpy(),'z2':z*z})
        def meat(group):
            sums=pd.Series(z*e).groupby(group.to_numpy()).sum().to_numpy();return sums@sums
        var=(meat(q.pair)+meat(q.block)-meat(q.pair+'|'+q.block))/den**2
        out.append(dict(term=t,coef=float(b[k]),cluster_se=float(np.sqrt(var)) if var>=0 and q.block.nunique()>=5 else np.nan,n=len(q),pairs=q.pair.nunique(),sites=q.site_key.nunique(),blocks=q.block.nunique(),grids=q.grid.nunique(),max_block_info=info.groupby('block').z2.sum().max()/den,max_pair_info=info.groupby('pair').z2.sum().max()/den,residual_sd=np.sqrt(den/len(q))))
    return out
rows=[];loo=[]; cor=[]
for name,f in frames.items():
    assert set(f.species_a)|set(f.species_b)<=set(P)
    d=f.merge(M,on=['block','site'],validate='many_to_one').dropna(subset=['rain_cv','phy_distance']).copy()
    d['same']=[int(P[a]==P[b]) for a,b in zip(d.species_a,d.species_b)];assert (d.same==(d.portfolio==0)).all()
    d['pair']=d.species_a+'|'+d.species_b; d['site_key']=d.block+'|'+d.site
    d['rain']=d.rain_cv*10;d['phy']=d.phy_distance/100
    cols=['rain','density','season_balance','river']
    cc=d.drop_duplicates('site_key')[cols].corr(); cc.to_csv(O/'site_correlations.csv')
    for kind in ['pair_block','pair_site']:
        for model,terms in [('rain',['rain']),('joint',cols),('hydro',cols[1:])]:
            base=dict(dataset=name,model=model,fe=kind)
            fits=fit(d,kind,terms)
            rows.extend(dict(**base,**a) for a in fits)
            if model!='joint':continue
            for g in ['block','pair']:
                for val in sorted(d[g].unique()):
                    loo.extend(dict(**base,omit_type=g,omitted=val,**a) for a in fit(d[d[g]!=val],kind,terms))
R=pd.DataFrame(rows);L=pd.DataFrame(loo)
R.to_csv(O/'models.csv',index=False);L.to_csv(O/'leave_out.csv',index=False)
print(json.dumps(summary,indent=2));print(R.to_string(index=False))
print(L.groupby(['dataset','fe','term','omit_type']).coef.agg(['count','min','max']).to_string())
