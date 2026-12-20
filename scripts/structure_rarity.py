"""Category-wise decomposition using the fixed donor model of PR47."""
from pathlib import Path
source = Path(__file__).with_name('fixed_pool.py')
exec(compile(source.read_text().split('rows=[]\ndetails=[]')[0], str(source), 'exec'))
out = Path('results/structure_rarity')
out.mkdir(exist_ok=True, parents=True)
predict = model(set())
observed = np.round(W @ base, 12)
counts = B[sorted(pool)].sum(axis=0)
mound = labels.index('foam_insect_mound')
assert np.allclose(observed.sum(axis=1), [.04562742328,.03886132126])
assert np.allclose(observed[:,mound], [.02685710126,.02984755817])
rng = np.random.default_rng(4627)
draws = []
for repeat in range(4999):
    region = reg.copy()
    for group in G:
        region[group] = rng.permutation(reg[group])
    draws.append(np.round(W @ predict(region),12))
draws = np.array(draws)
rows = []
trends = []
for scale, km in enumerate([200,100]):
    full = observed[scale].sum()
    null = draws[:,scale,:]
    for j, label in enumerate(labels):
        loss = observed[scale,j]
        remaining = full - loss
        rows.append((km,label,counts[j],loss,remaining,(1+(null.sum(1)-null[:,j]>=remaining-1e-10).sum())/5000))
    for subset,keep in [('all',counts>0),('without_mound',(counts>0)&(np.arange(len(labels))!=mound))]:
        rarity = pd.Series(-counts[keep]).rank().to_numpy().copy()
        rarity -= rarity.mean()
        for metric in ['signed','absolute']:
            values = np.vstack([observed[scale,keep],null[:,keep]])
            if metric=='absolute': values=np.abs(values)
            ranks=pd.DataFrame(values).rank(axis=1).to_numpy().copy()
            ranks-=ranks.mean(axis=1,keepdims=True)
            denom=np.linalg.norm(ranks,axis=1)*np.linalg.norm(rarity)
            corr=np.divide(ranks@rarity,denom,out=np.zeros(len(ranks)),where=denom>0)
            assert denom[0]>0
            trends.append((km,subset,metric,keep.sum(),corr[0],corr[1:].mean(),(1+sum(corr[1:]>=corr[0]-1e-10))/5000,sum(denom[1:]==0)))
pd.DataFrame(rows,columns=['km','structure','species','contribution','remaining','p_remaining']).to_csv(out/'structures.csv',index=False)
pd.DataFrame(trends,columns=['km','subset','metric','categories','spearman','null_mean','upper_p','constant_null']).to_csv(out/'trends.csv',index=False)
