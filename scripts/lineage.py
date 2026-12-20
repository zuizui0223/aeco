from displacement import paths
from pathlib import Path
from functools import lru_cache
from math import comb
import numpy as np
import pandas as pd
from collections import defaultdict,Counter
from pyproj import Transformer
from itertools import combinations

out=Path('results/lineage')
out.mkdir(exist_ok=True,parents=True)
t=pd.read_csv('rain.csv').query('built_n>0').merge(pd.read_csv('species_portfolios.csv')[['species','range_bin']]).reset_index(drop=True)
assert len(t)==439
names=t.species.values
tree=paths(Path('consensus.tre').read_text())
matched=frozenset(i for i,s in enumerate(names) if s in tree)
assert len(matched)==409
branches=defaultdict(set)
for i in matched:
    for b in tree[names[i]]:branches[b].add(i)
taxa=[(k,x,frozenset(q)) for k in ['family_as_used','genus'] for x,q in t.groupby(k).indices.items()]
seen=set()
for b,q in sorted(branches.items()):
    q=frozenset(q)
    if q==matched or q in seen:continue
    seen.add(q)
    taxa.append(('branch',str(b),q))
labels=sorted(set(';'.join(t.portfolio).split(';'))-{'no_documented_external_construction'})
B=np.array([[int(l in s.split(';')) for l in labels] for s in t.portfolio])
assert len(labels)==13 and np.array_equal(B.sum(1),t.built_n)
cells=pd.read_csv('cells.csv.gz')
x,y=Transformer.from_crs(4326,6933,always_xy=True).transform(cells.x.values,cells.y.values)
frames=[]
for scale in [200,100]:
    g=pd.read_csv(f'architecture_grid_{scale}km.csv')
    c=cells[['species']].assign(ix=np.floor(x/(1000*scale)).astype(int),iy=np.floor(y/(1000*scale)).astype(int)).drop_duplicates()
    w=c.merge(g.reset_index()[['ix','iy','index']]).merge(t.reset_index()[['species','index']],on='species')
    A=np.zeros((len(t),len(g)),dtype=np.int16)
    A[w.index_y,w.index_x]=1
    keep=A.sum(0)>=2
    g=g[keep]
    A=A[:,keep]
    assert len(g)=={200:983,100:3071}[scale]
    assert np.array_equal(((A.T@B)>0).sum(1),g.architecture_richness)
    frames.append((A,g))
A=np.hstack([e[0] for e in frames])
W=np.zeros((2,A.shape[1]))
blocks=[]
for k,(_,g) in enumerate(frames):
    j=0 if k==0 else len(frames[0][1])
    W[k,j:j+len(g)]=1/g.block.map(g.block.value_counts())/g.block.nunique()
    blocks.extend(g.block)
assert np.allclose(W.sum(1),1)
@lru_cache(None)
def kernel(sizes,m):
    # Count overlap of original and reassigned local subsets under random subdivision.
    dp={(0,0):1}
    for n in sizes:
        nxt=defaultdict(int)
        for (u,v),a in dp.items():
            for h in range(min(n,m-u)+1):
                for j in range(max(0,2*h-n),h+1):
                    nxt[u+h,v+j]+=a*comb(h,j)*comb(n-h,h-j)
        dp=nxt
    p=np.array([dp[m,j]/comb(sum(sizes),m) for j in range(m+1)])
    assert np.isclose(p.sum(),1)
    return p
@lru_cache(None)
def miss(n,k,m):
    return comb(n-k,m)/comb(n,m)
@lru_cache(None)
def reference(sizes,m,k,h):
    n=sum(sizes)
    return sum(a*miss(m,h,j)*miss(n-m,k-h,m-j) for j,a in enumerate(kernel(sizes,m)) if a)
def check():
    for n in range(3,8):
        for a in range(1,n):
            for m in range(1,n):
                for k in range(1,n):
                    h=min(m,k)
                    vals=[]
                    for q in combinations(range(n),a):
                        u=sum(i<m for i in q)
                        v=sum(i<k for i in q)
                        vals.append(miss(a,v,u)*miss(n-a,k-v,m-u))
                    assert np.isclose(np.mean(vals),reference((a,n-a),m,k,h))
check()
reg=t.dominant_region.to_numpy()
@lru_cache(maxsize=600)
def factor(q):
    idx=np.array(sorted(q))
    loc=np.flatnonzero(A[idx].any(0))
    cats=np.flatnonzero(B[idx].any(0))
    X=A[np.ix_(idx,loc)]
    Y=B[np.ix_(idx,cats)]
    real=np.ones((len(loc),len(cats)))
    sub=[np.flatnonzero(reg[idx]==r) for r in np.unique(reg[idx])]
    for z in sub:
        mm=X[z].sum(0)
        kk=Y[z].sum(0)
        lut=np.array([[miss(len(z),int(k),m) for k in kk] for m in range(mm.max(initial=0)+1)])
        real*=lut[mm]
    if len(sub)==1 or (Y==Y[0]).all():rand=real
    else:
        sizes=tuple(sorted(map(len,sub)))
        m=X.sum(0)
        h=X.T@Y
        rand=np.empty_like(real)
        for j,k in enumerate(Y.sum(0)):
            for l in range(len(loc)):
                rand[l,j]=reference(sizes,int(m[l]),int(k),int(h[l,j]))
    return np.ix_(loc,cats),real,rand
groups=[frozenset(q) for q in t.groupby(['family_as_used','range_bin','built_n','total_n']).indices.values()]
def calc(drop):
    a=np.ones((A.shape[1],len(labels)))
    b=a.copy()
    for g in groups:
        if g<=drop:continue
        ix,r,s=factor(g-drop)
        a[ix]*=r
        b[ix]*=s
    return a-b,a
allids=frozenset(range(len(t)))
uncertain=frozenset(t.index[(t.genus=='Rhombophryne')|t.species.isin(['Rhacophorus arboreus','Rhacophorus schlegelii'])])
def score(v):return W@v.sum(1)
base,real=calc(set())
print('real',score(1-real),'shift',score(base),flush=True)
assert np.allclose(score(1-real),[2.496602078,2.472205276],atol=1e-8,rtol=0)
rows=[]
members=[]
details=[]
blocks=np.array(blocks)
for kind,x,q in taxa:
    if kind=='branch':
        for i in sorted(q):members.append((x,names[i]))
for frame,omit in [('original',frozenset()),('screened',uncertain),('tree',allids-matched)]:
    full=calc(omit)[0]
    orig=score(full)
    print(frame,orig,flush=True)
    for kind,x,q in taxa:
        q=q-omit
        if not q or q==allids-omit:continue
        rem=calc(omit|q)[0]
        loss=full-rem
        sample=t.loc[sorted(q)]
        counts=sample.dominant_region.value_counts()
        row=dict(frame=frame,kind=kind,name=x,n=len(q),genera=';'.join(sorted(sample.genus.unique())),region=counts.index[0],fraction=counts.iloc[0]/len(q))
        for k,scale in enumerate([200,100]):
            w=W[k]
            val=w@loss.sum(1)
            row.update({f'full{scale}':orig[k],f'loss{scale}':val,f'remain{scale}':orig[k]-val})
        rows.append(row)
        if frame=='original' and row['loss200']>.003:
            for block in np.unique(blocks[W[0]>0]):
                mask=blocks==block
                contrib=W[0,mask]@loss[mask]
                for label,num in zip(labels,contrib):
                    if abs(num)>1e-12:details.append((kind,x,block,label,num))
r=pd.DataFrame(rows)
r.to_csv(out/'deletions.csv',index=False)
pd.DataFrame(members,columns=['branch','species']).to_csv(out/'members.csv',index=False)
pd.DataFrame(details,columns=['kind','name','block','type','loss200']).to_csv(out/'localization.csv',index=False)
for k,d in r[r.frame=='original'].groupby('kind'):
    print(k,len(d),d.nlargest(6,'loss200')[['name','n','loss200','loss100']].to_string(index=False))
# Compare selected deletions to equal-count removals. Hold each stratum's
# deletion count fixed for genera and clades. Families require a global pool.
rng=np.random.default_rng(201226)
bench=[]
for kind,x,q in taxa:
    if x not in ['Microhylidae','Leptodactylidae','Rhombophryne','Leptodactylus','Engystomops','Lithodytes','6992','7054','8153','6831']:continue
    diff=base-calc(q)[0]
    footprint=A[sorted(q)].any(0)
    hit=score(diff*footprint[:,None])
    obs=score(diff)
    source=[allids] if kind=='family_as_used' else groups
    samplers=[(sorted(g),len(g&q)) for g in source if g&q]
    draws=[]
    for _ in range(199):
        remove=frozenset(int(j) for group,k in samplers for j in rng.choice(group,k,replace=False))
        draws.append(score(base-calc(remove)[0]))
    vals=np.array(draws)
    for j,scale in enumerate([200,100]):
        bench.append(dict(kind=kind,name=x,scale=scale,n=len(q),loss=obs[j],inside=hit[j],outside=obs[j]-hit[j],random_mean=vals[:,j].mean(),q025=np.quantile(vals[:,j],.025),q975=np.quantile(vals[:,j],.975),upper=(1+sum(vals[:,j]>=obs[j]-1e-12))/200))
pd.DataFrame(bench).to_csv(out/'controls.csv',index=False)
print(pd.DataFrame(bench).query('scale==200').to_string(index=False))
# Joint removal of the two single-species genera and both leading genera.
joint=[]
for gs in [('Engystomops','Lithodytes'),('Leptodactylus','Rhombophryne')]:
    for frame,o in [('original',frozenset()),('screened',uncertain)]:
        a=score(calc(o|frozenset(t.index[t.genus.isin(gs)]))[0])
        joint.append(dict(frame=frame,excluded='+'.join(gs),remain200=a[0],remain100=a[1]))
pd.DataFrame(joint).to_csv(out/'joint.csv',index=False)

targets=['Engystomops pustulosus','Lithodytes lineatus']
def stratum(s):
    i=t.index[t.species==s][0]
    return sorted(next(g for g in groups if i in g))
pairs=[]
for i in stratum(targets[0]):
    for j in stratum(targets[1]):
        val=score(calc(uncertain|{i,j})[0])
        pairs.append(dict(a=names[i],b=names[j],remain200=val[0],remain100=val[1]))
pd.DataFrame(pairs).to_csv(out/'matched_pairs.csv',index=False)
