"""Reuse the frozen PR44/45 functions without running their batch exports."""
from pathlib import Path
from types import SimpleNamespace
def setup(name,stop):
    path=Path(__file__).with_name(name+'.py')
    code=path.read_text()
    assert stop in code
    scope={}
    exec(compile(code.split(stop)[0],str(path),'exec'),scope)
    return SimpleNamespace(**scope)
L=setup('lineage','rows=[]')
O=setup('origins','summary=[]')
import numpy as np
import pandas as pd
import re
out=Path('results/rhombophryne')
out.mkdir(exist_ok=True,parents=True)
t=L.t
q=frozenset(t.index[t.genus=='Rhombophryne'])
assert len(q)==29
d=t.loc[sorted(q),['species','portfolio','dominant_region','range_bin']].copy()
st=set('analamaina be gimmeli grandis hara kibomena madagascariensis megsoni miery psologlossa pygmaea roseifemoralis staffordi tetradactyla tridactyla'.split())
def genus(s):
    if s in st:return 'Stumpffia'
    return dict(alluaudi='Plethodontohyla',helenae='Anilany').get(s,'Rhombophryne')
d['ep']=d.species.str.split().str[-1]
d['audit']=d.ep.map(genus)
d['new']=d.audit+' '+d.ep
r=frozenset(d.index[d.audit=='Rhombophryne'])
assert len(r)==12 and d.loc[sorted(r),'portfolio'].eq('foam_burrow').all()
c=L.cells[L.cells.species.isin(d.species)].copy()
c['box']=c.x.between(43,51)&c.y.between(-26,-11)
d['cells']=d.species.map(c.groupby('species').size())
d['in_box']=d.species.map(c.groupby('species').box.sum())
assert d.cells.notna().all()
rng=np.random.default_rng(4512)
res=[]
trees=[('S3',Path('best.tre').read_text()),('Jetz',Path('consensus.tre').read_text())]
trees.extend((str(i+1),v) for i,v in enumerate(filter(str.strip,Path('boot.tre').read_text().split(';'))))
assert len(trees)==102
for src,raw in trees:
    tips=set(re.findall(r"(?<=[(,])[^():,;]+(?=:)",raw.replace('_',' ').replace("'","")))
    match={i:next((s for s in dict.fromkeys([a.new,a.species,'Stumpffia '+a.ep] if a.ep=='helenae' else [a.new,a.species]) if s in tips),None) for i,a in d.iterrows()}
    if src in ['S3','Jetz']:d[src]=pd.Series(match)
    for frame,ids in [('legacy',q),('narrow',r),('strict11',r-set(d.index[d.ep=='mangabensis']))]:
        m={v:i for i,v in match.items() if i in ids and v}
        if not m:continue
        tree,sp=O.prune(raw,set(m))
        assert len(sp)==len(m)
        ones={s for s in sp if d.at[m[s],'portfolio']=='foam_burrow'}
        states=O.recon(tree,ones)
        cost=min(a[0] for a in states)
        roots=[i for i,a in enumerate(states) if a[0]==cost]
        p=np.nan
        if 0<len(ones)<len(sp):
            X=rng.random((9999,len(sp))).argsort(1)<len(ones)
            null=O.steps(tree,{s:i for i,s in enumerate(sp)},X).min(0)
            p=(1+sum(null<=cost))/10000
        if src in ['S3','Jetz']:(out/(src+frame+'.txt')).write_text(repr(tree)+'\n')
        res.append([src,frame,len(sp),len(ones),cost,'|'.join(map(str,roots)),p])
d.to_csv(out/'audit.csv',index=False)
a=pd.DataFrame(res,columns=['tree','set','tips','burrow','steps','root','p'])
a.to_csv(out/'trees.csv',index=False)
print(a.head(6),a.iloc[6:].groupby(['set','tips','burrow','steps','root']).size().head(20))
# Keep grid and block weights frozen. Contrast local and indirect effects.
rows=[]
for name,drop in [('legacy',q),('narrow',r),('strict11',r-set(d.index[d.ep=='mangabensis'])),('Stumpffia',frozenset(d.index[d.audit=='Stumpffia'])),('others',q-r)]:
    hit=L.A[sorted(drop)].any(0)
    diff=L.base-L.calc(drop)[0]
    for j,scale in enumerate([200,100]):
        rows.append([name,len(drop),scale,L.score(L.base)[j],L.score(L.base-diff)[j],L.score(diff)[j],L.score(diff*hit[:,None])[j],L.score(diff*(~hit[:,None]))[j]])
b=pd.DataFrame(rows,columns=['set','n','km','full','remaining','loss','inside','outside'])
print(b.to_string(index=False))
b.to_csv(out/'effects.csv',index=False)
# Shuffle whole occupancy maps with their region within matched pools.
# Deleting the focal species changes the reference too, so recompute both.
groups=[g for g in L.groups if g&q]
idx=np.array(sorted(set.union(*map(set,groups))))
orig=L.A[idx].copy()
reg=L.reg[idx].copy()
null=[]
for rep in range(499):
    perm=dict()
    for g in groups:perm.update(zip(sorted(g),rng.permutation(sorted(g))))
    order=[perm[i] for i in idx]
    L.A[idx]=L.A[order]
    L.reg[idx]=L.reg[order]
    L.factor.cache_clear()
    full=L.calc(set())[0]
    null.append(np.concatenate([L.score(full-L.calc(drop)[0]) for drop in (q,r)]))
    L.A[idx]=orig
    L.reg[idx]=reg
z=np.array(null)
obs=b.loss.values[:4]
u=b.iloc[:4,:3].copy()
u['loss']=obs
u['mean']=z.mean(0)
u['upper']=(1+(z>=obs-1e-10).sum(0))/500
print(u)
u.to_csv(out/'geography.csv',index=False)
