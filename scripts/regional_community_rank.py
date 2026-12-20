"""Post-hoc paired rank diagnostic from the archived Actions fold scores."""
from pathlib import Path
import pandas as pd
import numpy as np
out=Path('results/regional_community_composition')
d=pd.read_csv(out/'folds.csv')
rows=[]
for key,g in d.groupby(['km','scope','buffer']):
    a=g.pivot(index='block',columns='model',values='rho')
    for baseline in ('controls','overlap'):
        for mod in ('phylogeny','combinations','combined'):
            change=(a[mod]-a[baseline]).dropna()
            units=np.array([f'{int(x)//2}_{int(y)//2}' for x,y in (s.split('_') for s in change.index)])
            groups=[np.flatnonzero(units==u) for u in np.unique(units)]
            rng=np.random.default_rng(52021)
            draw=[change.to_numpy()[np.concatenate([groups[i] for i in rng.integers(len(groups),size=len(groups))])].mean() for _ in range(4999)]
            rows.append([*key,baseline,mod,len(change),len(groups),int((change>0).sum()),change.mean(),*np.quantile(draw,[.025,.975])])
pd.DataFrame(rows,columns=['km','scope','buffer','baseline','model','blocks','superblocks','blocks_improved','rho_gain','q025','q975']).to_csv(out/'rank_incremental.csv',index=False)
