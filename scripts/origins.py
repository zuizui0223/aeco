from pathlib import Path
import numpy as np
import pandas as pd
import re,hashlib
from itertools import combinations
from collections import Counter
out=Path('results/origins')
out.mkdir(exist_ok=True,parents=True)
t=pd.read_csv('rain.csv').query('family_as_used=="Leptodactylidae" and built_n>0').set_index('species')
cells=pd.read_csv('cells.csv.gz')
occ={s:set(zip(d.x,d.y)) for s,d in cells.groupby('species') if s in t.index}
def centroid(s):
    x,y=np.radians(np.array(sorted(occ[s])).T)
    v=np.array([np.cos(x)*np.cos(y),np.sin(x)*np.cos(y),np.sin(y)]).mean(1)
    return v/np.linalg.norm(v)
def prune(raw,names):
    stack=[]
    count=Counter()
    for m in re.finditer(r'\(|\)|(?<=[(,])[^():,;]+(?=:)',raw.strip()):
        x=m.group().strip()
        if x=='(':stack.append([])
        elif x==')':
            c=stack.pop()
            tree=tuple(c) if len(c)>1 else c[0] if c else None
            if stack and c:stack[-1].append(tree)
        else:
            s=x.strip("'").replace('_',' ')
            if s in names:
                stack[-1].append(s)
                count[s]+=1
    assert not stack and max(count.values())==1
    return tree,sorted(count)
def steps(tree,ix,X):
    if isinstance(tree,str):
        a=X[:,ix[tree]].astype(int)
        return np.stack([a,1-a])*100
    total=np.zeros((2,len(X)),int)
    for sub in tree:
        c=steps(sub,ix,X)
        total+=np.minimum(c,c[::-1]+1)
    return total
def recon(tree,ones):
    # Each state gives cost and min/max gains conditional on that node state.
    if isinstance(tree,str):return [(0 if b==int(tree in ones) else 100,0,0) for b in [0,1]]
    children=[recon(s,ones) for s in tree]
    ans=[]
    for b in [0,1]:
        cost=lo=hi=0
        for child in children:
            scores=[c[0]+int(i!=b) for i,c in enumerate(child)]
            best=min(scores)
            opts=[i for i in [0,1] if scores[i]==best]
            cost+=best
            lo+=min(child[i][1]+int(i>b) for i in opts)
            hi+=max(child[i][2]+int(i>b) for i in opts)
        ans.append((cost,lo,hi))
    return ans
def degree(tree):
    if isinstance(tree,str):return 0
    return max(len(tree),max(map(degree,tree)))
def run(raw,source,frame,names,boot=False):
    tree,sp=prune(raw,names)
    ix={s:i for i,s in enumerate(sp)}
    n=len(sp)
    if not boot:
        C=np.array([centroid(s) for s in sp])
        dist=6371*np.arccos(np.clip(C@C.T,-1,1))
        overlap=np.array([[len(occ[i]&occ[j])/len(occ[i]|occ[j]) for j in sp] for i in sp])
        np.fill_diagonal(dist,0)
        np.fill_diagonal(overlap,0)
    for site in ['foam_burrow','foam_floating','foam_depression','foam_insect_mound']:
        ones={s for s in sp if site in t.at[s,'portfolio'].split(';')}
        k=len(ones)
        if k==0 or k==n:continue
        state=recon(tree,ones)
        m=min(v[0] for v in state)
        roots=[i for i in range(2) if state[i][0]==m]
        row=dict(source=source,frame=frame,site=site,n=n,carriers=k,max_children=degree(tree),changes=m,root='|'.join(map(str,roots)),min_gains=min(state[i][1] for i in roots),max_gains=max(state[i][2] for i in roots))
        if boot:
            bootstrap.append(row)
            continue
        if frame=='genus' and k>1:
            combos=np.array(list(combinations(range(n),k)))
            X=np.zeros((len(combos),n),np.int8)
            X[np.arange(len(X))[:,None],combos]=1
            cost=steps(tree,ix,X).min(0)
            obs=np.flatnonzero((X==np.array([s in ones for s in sp])).all(1)).item()
            assert cost[obs]==m
            row.update(assignments=len(X),tail_steps=(cost<=m).mean(),mean_steps=cost.mean())
            # Preserve prevalence and exact minimum steps. Tighten with range-size composition.
            size=np.floor(np.log10([len(occ[s]) for s in sp])).astype(int)
            bins=X@np.eye(size.max()+1)[size]
            for key,mask in [('same_steps',cost==m),('same_steps_size',(cost==m)&(bins==bins[obs]).all(1))]:
                for metric,M,sign in [('distance_km',dist,1),('range_jaccard',overlap,-1)]:
                    vals=((X@M)*X).sum(1)/(k*(k-1))
                    geo.append(dict(source=source,site=site,reference=key,metric=metric,observed=vals[obs],mean=vals[mask].mean(),support=mask.sum(),tail=(sign*(vals[mask]-vals[obs])<=1e-9).mean()))
        summary.append(row)
    if not boot:(out/f'{source}_{frame}.txt').write_text(repr(tree)+'\n')
summary=[];geo=[];bootstrap=[]
best=Path('best.tre').read_text()
assert hashlib.sha256(Path('best.tre').read_bytes()).hexdigest()=='d871f3643575709e846f167ce297834a63afe21743296902d1548db4b4691e90'
for source,tree in [('Portik',best),('Jetz',Path('consensus.tre').read_text())]:
    for frame,names in [('genus',set(t.index[t.genus=='Leptodactylus'])),('family',set(t.index)),('branch6992',set(t.index[t.genus.isin(['Adenomera','Leptodactylus','Lithodytes'])]))]:
        run(tree,source,frame,names)
pd.DataFrame(summary).to_csv(out/'summary.csv',index=False)
pd.DataFrame(geo).to_csv(out/'geography.csv',index=False)
bootpath=Path('boot.tre')
trees=[s.strip()+';' for s in bootpath.read_text().split(';') if s.strip()]
print(len(trees),trees[0][:80],flush=True)
assert len(trees)==100
for i,raw in enumerate(trees):
    run(raw,i+1,'genus',set(t.index[t.genus=='Leptodactylus']),True)
b=pd.DataFrame(bootstrap)
assert len(b)==300 and b.n.eq(19).all()
b.to_csv(out/'bootstrap.csv',index=False)
b.groupby(['site','changes','root','min_gains','max_gains']).size().rename('trees').to_csv(out/'frequencies.csv')
(out/'bootstrap.sha256').write_text(hashlib.sha256(bootpath.read_bytes()).hexdigest()+'\n')
