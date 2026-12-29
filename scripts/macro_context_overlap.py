"""Within-pair rainfall moderation, fixed observed candidate graph.
Calling/collection overlap, not observed egg deposition or competition.
"""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import lsmr
D=Path('inputs/axes');O=Path('results/macro_context');O.mkdir(parents=True,exist_ok=True)
assert hashlib.sha256((D/'species_axes.csv').read_bytes()).hexdigest()=='b7cf4431fea362ab1c07f25bc4d94ae4f27ce3422d2283d6c45d5c4024cef136'
pool=pd.read_csv(D/'species_axes.csv');assert len(pool)==pool.species.nunique()==408
P=pool.set_index('species').portfolio.to_dict()
names=['frog_event','frog_month','voucher_local','forti_literature_month','forti_observation_month','anuraset_event']
# All slopes per 0.1 increase in rainfall CV; no extrapolation or bin threshold.
def prune(d,groups):
    d=d.copy()
    while len(d):
        keep=np.ones(len(d),bool)
        for g in groups: keep &= d[g].map(d[g].value_counts()).to_numpy()>1
        if keep.all():break
        d=d.loc[keep].copy()
    return d
def absorb(A,codes):
    n=len(A); rows=[];cols=[];offset=0
    for c in codes:
        rows.extend(range(n));cols.extend(c+offset);offset+=int(c.max())+1
    F=coo_matrix((np.ones(len(rows)),(rows,cols)),shape=(n,offset)).tocsr()
    out=[]
    for y in A.T:
        fit=lsmr(F,y,atol=1e-12,btol=1e-12,maxiter=10000)
        r=y-F@fit[0]
        if np.max(np.abs(F.T@r))>1e-6: raise RuntimeError('FE projection failed')
        out.append(r)
    return np.column_stack(out)
def fit(d,kind,eff):
    groups=['pair','site_key'] if kind=='pair_site' else ['pair','block']
    q=prune(d,groups)
    if len(q)<10:return None
    X={'same_x_rain':q.same*q.rain10,'phy_x_rain':q.phy100*q.rain10}
    if kind!='pair_site': X['rain10']=q.rain10
    if eff:
        X['log_calls_low']=np.log1p(np.minimum(q.calls_a,q.calls_b))
        X['log_calls_high']=np.log1p(np.maximum(q.calls_a,q.calls_b))
        if kind!='pair_site' and 'site_events' in q:X['log_site_events']=np.log1p(q.site_events)
    keys=list(X);A=np.column_stack([q.positive,*X.values()])
    R=absorb(A,[pd.factorize(q[g],sort=True)[0] for g in groups]);y=R[:,0];x=R[:,1:]
    # Drop only nuisance variables that have no within-FE variation. Main interaction must vary.
    active=np.linalg.norm(x,axis=0)>1e-8
    if not active[0]:return None
    active_keys=np.array(keys)[active].tolist();x=x[:,active]
    if np.linalg.matrix_rank(x)<x.shape[1]:return None
    b=np.linalg.lstsq(x,y,rcond=None)[0];e=y-x@b
    # Partial out other covariates to quantify effective support for focal slope.
    z=x[:,0] if x.shape[1]==1 else x[:,0]-x[:,1:]@np.linalg.lstsq(x[:,1:],x[:,0],rcond=None)[0]
    if np.linalg.norm(z)<1e-8:return None
    den=z@z
    # Cluster sandwich without small-sample p-values; 2-way pair and geographic block.
    def meat(g):
        s=pd.Series(z*e).groupby(q[g].to_numpy()).sum().to_numpy()
        return float(s@s)
    q=q.copy();q['intersection']=q.pair+'|'+q.block
    V=(meat('pair')+meat('block')-meat('intersection'))/den**2
    # Cluster influence and identifying information.
    information=pd.DataFrame({'block':q.block.to_numpy(),'pair':q.pair.to_numpy(),'same':q.same.to_numpy(),'z2':z*z})
    info=information.groupby('block').z2.sum()/den
    return dict(n=len(q),sites=q.site_key.nunique(),pairs=q.pair.nunique(),blocks=q.block.nunique(),same_pairs=q.loc[q.same==1,'pair'].nunique(),diff_pairs=q.loc[q.same==0,'pair'].nunique(),coef=float(b[0]),two_way_cluster_se=float(np.sqrt(V)) if V>=0 and q.block.nunique()>=5 and q.pair.nunique()>=10 else None,info_blocks=int((info>1e-6).sum()),max_block_information=float(info.max()),max_pair_information=float(information.groupby('pair').z2.sum().max()/den),rank=len(active_keys),rain_min=float(q.rain_cv.min()),rain_max=float(q.rain_cv.max()),coef_phy_x_rain=float(b[active_keys.index('phy_x_rain')]) if 'phy_x_rain' in active_keys else None)
coverage=[];res=[];loo=[]
for name in names:
    d=pd.read_csv(D/f'{name}_all.csv')
    assert set(d.species_a)|set(d.species_b)<=set(P)
    assert not d.duplicated(['block','site','species_a','species_b']).any()
    assert d.positive.isin([0,1]).all()
    d['same']=[int(P[a]==P[b]) for a,b in zip(d.species_a,d.species_b)]
    assert (d.same==(d.portfolio==0).astype(int)).all()
    d['pair']=['|'.join(sorted([a,b])) for a,b in zip(d.species_a,d.species_b)]
    d['site_key']=d.block+'|'+d.site.astype(str)
    d=d.dropna(subset=['rain_cv','phy_distance']).copy()
    d['rain10']=10*d.rain_cv; d['phy100']=d.phy_distance/100
    for same,g in d.groupby('same'):
        pair=g.groupby('pair')
        coverage.append(dict(dataset=name,same=int(same),edges=len(g),positive=int(g.positive.sum()),sites=g.site_key.nunique(),pairs=g.pair.nunique(),blocks=g.block.nunique(),pairs_varying_rain=int((pair.rain_cv.nunique()>1).sum()),pairs_varying_outcome=int((pair.positive.nunique()>1).sum()),rain_min=g.rain_cv.min(),rain_max=g.rain_cv.max()))
    for kind in ['pair_block','pair_site']:
        for eff in [False,True]:
            if eff and name not in ['frog_event','frog_month']:continue
            f=fit(d,kind,eff)
            base=dict(dataset=name,model=kind,effort=eff)
            if f is None:
                res.append(dict(**base,status='NOT_IDENTIFIABLE'));continue
            res.append(dict(**base,status='DESCRIPTIVE',**f))
            for block in sorted(d.block.unique()):
                r=fit(d[d.block!=block],kind,eff)
                loo.append(dict(**base,removed_type='block',removed=block,coef=None if r is None else r['coef'],n=None if r is None else r['n'],info_blocks=None if r is None else r['info_blocks'],max_block_information=None if r is None else r['max_block_information']))
            if name in ['frog_event','frog_month']:
                for pair in sorted(d.pair.unique()):
                    r=fit(d[d.pair!=pair],kind,eff)
                    loo.append(dict(**base,removed_type='pair',removed=pair,coef=None if r is None else r['coef'],n=None if r is None else r['n'],info_blocks=None if r is None else r['info_blocks'],max_block_information=None if r is None else r['max_block_information']))
pd.DataFrame(coverage).to_csv(O/'coverage.csv',index=False)
r=pd.DataFrame(res);r.to_csv(O/'models.csv',index=False)
l=pd.DataFrame(loo);l.to_csv(O/'leave_out.csv',index=False)
print(r.to_string(index=False))
if len(l):print(l.groupby(['dataset','model','effort','removed_type']).coef.agg(['count','min','max']).to_string())
