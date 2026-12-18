"""Use the archived tree and cells plus V3.5 species_rainfall.csv. See accompanying report."""
import hashlib, itertools, re
from pathlib import Path
import pandas as pd
import numpy as np

def paths(tree):
    # Strict parser for the pinned tree with unlabelled internal nodes.
    it=iter(re.findall(r'[^(),:;]+|[(),:;]',tree.strip()))
    tips={}
    ids=itertools.count()
    def node(token,anc):
        k=next(ids)
        path=anc+[k]
        if token=='(':
            node(next(it),path)
            while (end:=next(it))==',':
                node(next(it),path)
            assert end==')'
        else:
            name=token.replace('_',' ')
            assert name not in tips
            tips[name]=path
        if k:
            assert next(it)==':'
            lengths[k]=float(next(it))
    lengths={0:0}
    node(next(it),[])
    assert next(it)==';' and next(it,None) is None and len(tips)==7239
    return {s:{k:lengths[k] for k in path} for s,path in tips.items()}

def pairs():
    assert hashlib.sha256(Path('consensus.tre').read_bytes()).hexdigest()=='5468a97e294f1ea8693bf9abbd85c5b81485de91bd95b835a1da42d5ec16bdf2'
    assert hashlib.sha256(Path('rain.csv').read_bytes()).hexdigest()=='992512548d0224d941907bdb3a8620a1c1b4fc1935ffeb6b3837e7c9fca88b39'
    tree=paths(Path('consensus.tre').read_text())
    d=pd.read_csv('rain.csv').query('built_n>0 and rain_supported').set_index('species')
    d=d[d.index.isin(tree)]
    assert len(d)==409 and d.index.is_unique
    cells=pd.read_csv('cells.csv.gz')
    occ={s:set(zip(z.x,z.y)) for s,z in cells.groupby('species')}
    centers={}
    for s in d.index:
        x,y=np.radians(np.array(list(occ[s])).T)
        v=np.array([np.cos(y)*np.cos(x),np.cos(y)*np.sin(x),np.sin(y)]).mean(1)
        centers[s]=v/np.linalg.norm(v)
    traits={s:set(t.split(';'))-{'no_documented_external_construction'} for s,t in d.portfolio.items()}
    assert all(len(traits[s])==r.built_n for s,r in d.iterrows())
    for family,z in d.groupby('family_as_used'):
        for i,j in itertools.combinations(z.index,2):
            a,b=occ[i],occ[j]
            shared=len(a&b)
            dist=sum(tree[i].get(k,tree[j].get(k)) for k in tree[i].keys()^tree[j].keys())
            km=6371*np.arccos(np.clip(centers[i]@centers[j],-1,1))
            yield dict(i=i,j=j,family=family,genus=z.at[i,'genus'] if z.at[i,'genus']==z.at[j,'genus'] else '',
                mismatch=1-len(traits[i]&traits[j])/len(traits[i]|traits[j]),
                overlap=shared/min(len(a),len(b)),contact=int(shared>0),multi=int(shared>=2),jaccard=shared/len(a|b),
                phylo=np.log1p(dist),rain=abs(np.log(z.at[i,'annual_mm']/z.at[j,'annual_mm'])),
                season=abs(z.at[i,'seasonality_cv']-z.at[j,'seasonality_cv']),
                space=np.log1p(km),size=abs(np.log(len(a)/len(b))),single=len(traits[i])==len(traits[j])==1,
                clean=not any(s.startswith('Rhombophryne ') or s in ['Rhacophorus arboreus','Rhacophorus schlegelii'] for s in [i,j]))

def center(z,cols,mode):
    v=z[cols].to_numpy(float)
    if mode=='group':
        return v-v.mean(0)
    # Complete undirected dyads, project off additive species effects.
    ids,code=np.unique(np.r_[z.i,z.j],return_inverse=True)
    n=len(ids)
    assert len(z)==n*(n-1)//2
    a,b=code.reshape(2,-1)
    totals=np.zeros((n,v.shape[1]))
    np.add.at(totals,a,v)
    np.add.at(totals,b,v)
    alpha=(totals-v.sum(0)/(n-1))/(n-2)
    u=v-alpha[a]-alpha[b]
    check=np.zeros_like(totals)
    np.add.at(check,a,u)
    np.add.at(check,b,u)
    assert abs(check).max()<1e-7
    return u

def fit(groups,cols,mode):
    matrices=[center(z,['mismatch']+cols,mode)/np.sqrt(len(z)) for z in groups.values()]
    def ols(arr):
        a=np.vstack(arr)
        b,_,rank,_=np.linalg.lstsq(a[:,1:],a[:,0],rcond=None)
        assert rank==len(cols)
        return b
    b=ols(matrices)
    loo=np.array([ols(matrices[:i]+matrices[i+1:]) for i in range(len(matrices))])
    for name,v,lo,hi in zip(cols,b,loo.min(0),loo.max(0)):
        yield dict(term=name,beta=v,leave_min=lo,leave_max=hi)

def signal(groups):
    rng=np.random.default_rng(371904)
    out=[]
    for name,z in groups.items():
        ids,code=np.unique(np.r_[z.i,z.j],return_inverse=True)
        a,b=code.reshape(2,-1)
        m=np.zeros((len(ids),len(ids)))
        m[a,b]=m[b,a]=z.mismatch
        idx=np.array([rng.permutation(len(ids)) for _ in range(1999)])
        y=np.vstack([z.mismatch.values,m[idx[:,a],idx[:,b]]])
        x=z[['phylo','rain','season','overlap']].to_numpy()
        out.append(((y-y.mean(1,keepdims=True))/y.std(1,keepdims=True))@((x-x.mean(0))/x.std(0))/len(z))
    values=np.mean(out,axis=0)
    return pd.DataFrame(dict(term=['phylo','rain','season','overlap'],mean_r=values[0],upper=(1+(values[1:]>=values[0]-1e-12).sum(0))/len(values),two_sided=(1+(abs(values[1:])>=abs(values[0])-1e-12).sum(0))/len(values)))

if __name__=='__main__':
    out=Path('results/displacement')
    out.mkdir(exist_ok=True,parents=True)
    d=pd.DataFrame(pairs())
    data=[]
    rows=[]
    for frame,x in [('clean',d[d.clean]),('all',d),('single',d[d.clean&d.single]),('families',d[d.clean])]:
        group='family' if frame=='families' else 'genus'
        groups={k:z for k,z in x.groupby(group) if k and len(z)>=6 and z.mismatch.nunique()>1 and z.contact.nunique()>1}
        if frame=='clean':
            signal(groups).to_csv(out/'marginal.csv',index=False)
        for k,z in groups.items():
            rows.append(dict(frame=frame,group=k,species=len(set(z.i)|set(z.j)),pairs=len(z),overlapping=z.contact.sum(),shared_mean=z[z.contact==1].mismatch.mean(),separate_mean=z[z.contact==0].mismatch.mean()))
        for mode in ['group','species']:
            for model,cols in [('raw',['overlap']),('spatial',['overlap','space','size']),('phylogenetic',['overlap','space','size','phylo']),('joint',['overlap','space','size','phylo','rain','season']),('binary',['contact','space','size','phylo','rain','season']),('symmetric',['jaccard','space','size','phylo','rain','season'])]:
                for result in fit(groups,cols,mode):
                    data.append(dict(frame=frame,adjustment=mode,model=model,**result))
    pd.DataFrame(rows).to_csv(out/'groups.csv',index=False)
    pd.DataFrame(data).to_csv(out/'fits.csv',index=False)

    core=d[d.clean]
    groups={k:z for k,z in core.groupby('genus') if k and len(z)>=6 and z.mismatch.nunique()>1 and z.contact.nunique()>1}
    tests=['overlap','contact','jaccard','multi']
    control=['space','size','phylo','rain','season']
    # Each column maps the original response to one adjusted coefficient.
    weights=[]
    for t in tests:
        X=np.vstack([center(z,[t]+control,'species')/np.sqrt(len(z)) for z in groups.values()])
        weights.append(np.linalg.pinv(X)[0])
    X=np.vstack([center(z,['contact','jaccard']+control,'species')/np.sqrt(len(z)) for z in groups.values()])
    weights.extend(np.linalg.pinv(X)[[0,1,4,5,6]])
    tests.extend(['step','gradient','phylo','rain','season'])
    W=np.stack(weights,axis=1)
    results=[]
    for design in ['genus','phylo','phylo_climate','phylo_climate_caliper']:
        rng=np.random.default_rng(20261218)
        B=4999
        dist=np.zeros((B+1,len(tests)))
        nswap=nchange=0
        exact=np.zeros((1,len(tests)))
        changed={}
        for k,z in groups.items():
            ids,code=np.unique(np.r_[z.i,z.j],return_inverse=True)
            a,b=code.reshape(2,-1)
            M=np.zeros((len(ids),len(ids)))
            M[a,b]=M[b,a]=z.mismatch
            swaps=[]
            perm=np.tile(np.arange(len(ids)),(B+1,1))
            if design=='genus':
                for row in perm[1:]:
                    rng.shuffle(row)
            else:
                terms=['phylo'] if design=='phylo' else ['phylo','rain','season']
                ranks=z[terms].rank(pct=True).to_numpy()
                score=(ranks**2).sum(1)
                used=set()
                changed[k]=0
                for h in np.argsort(score,kind='stable'):
                    if design.endswith('caliper') and max(ranks[h])>0.5:
                        continue
                    i,j=a[h],b[h]
                    if i in used or j in used:
                        continue
                    used.update((i,j))
                    nswap+=1
                    if M[i,j]>0:
                        nchange+=1
                        changed[k]+=1
                        swaps.append((i,j))
            start=sum(len(v) for key,v in groups.items() if key<k)
            if design!='genus':
                states=np.arange(2**len(swaps))
                perm=np.tile(np.arange(len(ids)),(len(states),1))
                for bit,(i,j) in enumerate(swaps):
                    take=(states>>bit)&1==1
                    perm[take,i],perm[take,j]=j,i
                local=M[perm[:,a],perm[:,b]]@W[start:start+len(z)]/np.sqrt(len(z))
                exact=(exact[:,None,:]+local[None,:,:]).reshape(-1,len(tests))
                continue
            # Residualized predictors are orthogonal to additive species terms.
            for left in range(0,B+1,250):
                p=perm[left:left+250]
                dist[left:left+250]+=M[p[:,a],p[:,b]]@W[start:start+len(z)]/np.sqrt(len(z))
        if design!='genus':
            dist=exact
            assert len(dist)==2**nchange
        print(design,changed)
        for j,t in enumerate(tests):
            v=dist[:,j]
            if t in ('overlap','contact','jaccard'):
                fit0=next(r for r in data if r['term']==t and r['frame']=='clean' and r['model'] in ['joint','binary','symmetric'] and r['adjustment']=='species')
                assert abs(fit0['beta']-v[0])<1e-9
            ref=v[1:] if design=="genus" else v
            results.append(dict(design=design,states=len(v),pairs=nswap if design!='genus' else '',discordant=nchange if design!='genus' else '',term=t,beta=v[0],two_tail=min(1.,2*min(np.mean(v>=v[0]-1e-12),np.mean(v<=v[0]+1e-12))),null_mean=ref.mean(),q025=np.quantile(ref,.025),q975=np.quantile(ref,.975),upper=np.mean(v>=v[0]-1e-12)))
    pd.DataFrame(results).to_csv(out/'swaps.csv',index=False)

    # Jointly estimate a step at first contact and a gradient among overlapping pairs.
    for keys in [list(groups),['Leptodactylus','Physalaemus'],['Chiromantis','Polypedates','Rhacophorus']]:
        A=np.vstack([center(groups[k],['mismatch','contact','jaccard']+control,'species')/np.sqrt(len(groups[k])) for k in keys])
        print(keys,np.linalg.lstsq(A[:,1:],A[:,0],rcond=None)[0][:2])
