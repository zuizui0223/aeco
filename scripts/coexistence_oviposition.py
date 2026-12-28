"""Competition-cue evidence ladder; frozen species pool, no proxy-to-primary promotion."""
from pathlib import Path
import hashlib,json
from collections import Counter
import pandas as pd
import numpy as np
from scipy.stats import binomtest

D=Path('data/literature/coexistence_oviposition')
O=Path('results/coexistence_oviposition')
O.mkdir(parents=True,exist_ok=True)
P=Path('inputs/species_axes.csv')
H='b7cf4431fea362ab1c07f25bc4d94ae4f27ce3422d2283d6c45d5c4024cef136'
assert hashlib.sha256(P.read_bytes()).hexdigest()==H
pool=pd.read_csv(P); assert len(pool)==pool.species.nunique()==408
port=pool.set_index('species').portfolio.to_dict()
def read(n):return pd.read_csv(D/(n+'.tsv'),sep='\t',keep_default_na=False)
studies=read('studies')
studies['focal_in_pool']=studies.focal_species.isin(port)
studies['same_portfolio_heterospecific_n']=[sum(a in port and b in port and a!=b and port[a]==port[b] for b in bs.split(';') if b) for a,bs in zip(studies.focal_species,studies.other_species)]
studies.to_csv(O/'evidence_ladder.csv',index=False)
short=read('shortlist_triage')
assert len(short)==short.doi.nunique()==38
lookup={k.lower():v for k,v in port.items()}
short['same_portfolio_heterospecific_pair_n']=[sum(lookup[a]==lookup[b] for i,a in enumerate(xs) for b in xs[i+1:]) for xs in short.fixed_pool_text_hits.str.split(';')]
short.to_csv(O/'shortlist_triage.csv',index=False)
sites=read('sites')
assert all(port[a]==port[b] and a!=b for a,b in zip(sites.focal,sites.competitor))
sites.to_csv(O/'site_contrasts_not_estimable.csv',index=False)
choice=read('choice_counts')
effects=[]
for r in choice.itertuples(index=False):
 assert r.species in port and r.control_options==r.cue_options==1
 n=r.control_choices+r.cue_choices
 b=binomtest(r.control_choices,n,.5)
 ci=b.proportion_ci(.95,method='exact')
 effects.append(dict(study_id=r.study_id,species=r.species,cue=r.cue,portfolio=port[r.species],control=r.control_choices,cue_choices=r.cue_choices,n=n,control_fraction=r.control_choices/n,ci_low=ci.low,ci_high=ci.high,odds_control_vs_cue=r.control_choices/r.cue_choices,p_two_sided=b.pvalue))
pd.DataFrame(effects).to_csv(O/'conspecific_choice_exact.csv',index=False)
h=read('halloy_table2'); assert len(h)==18 and h.groupby('size').pool.nunique().eq(6).all()
h['source']='Halloy 2006 Table 2'
h['nominal_significant']=h.reported_p_upper.ne('')
h.to_csv(O/'halloy_reported_table2.csv',index=False)
hs=h.groupby('size').agg(pools=('pool','nunique'),negative=('z',lambda x:int((x<0).sum())),positive=('z',lambda x:int((x>0).sum())),nominal_significant=('nominal_significant','sum')).reset_index()
hs.to_csv(O/'halloy_descriptive_only.csv',index=False)
# Estimate shift only for verified comparable matched environmental strata with
# directly surveyed named competitor presence and absence. No phylogenetic
# cross-study inference without repeated species/lineages and independent blocks.
c=read('primary_counts'); valid=[]; exclusions=[]
for key,g in c.groupby(['study_id','block','focal','competitor']):
 study,block,focal,comp=key
 reason=None
 if study not in set(studies.study_id):reason='unknown_study'
 elif focal not in port or comp not in port or focal==comp or port[focal]!=port[comp]:reason='pool_or_portfolio'
 elif set(g.context)!=set(['present','absent']):reason='missing_context'
 elif not all(g[x].eq('yes').all() for x in ['independent_clutches','documented_competitor_status','matched_environment']) or not g.source_locator.ne('').all():reason='unverified_design'
 elif g.duplicated(['context','category']).any():reason='duplicated_count'
 else:
  u=g[g.context=='present'].set_index('category');v=g[g.context=='absent'].set_index('category')
  if len(u)<2 or set(u.index)!=set(v.index):reason='incompatible_categories'
  else:
   v=v.reindex(u.index); a,b,A,B=np.array([u.used_n,v.used_n,u.available_n,v.available_n],float)
   if not np.isfinite([a,b,A,B]).all() or np.any(np.array([a,b,A,B])<0) or not np.equal([a,b,A,B], np.floor([a,b,A,B])).all() or np.any(A<=0) or np.any(B<=0) or a.sum()==0 or b.sum()==0:reason='invalid_counts'
 if reason:exclusions.append(dict(study=study,block=block,focal=focal,competitor=comp,reason=reason));continue
 x=(a+.5)/A;y=(b+.5)/B
 dist=float(np.abs(x/x.sum()-y/y.sum()).sum()/2)
 valid.append(dict(study=study,block=block,focal=focal,competitor=comp,selection_shift_tv=dist))
pd.DataFrame(valid,columns=['study','block','focal','competitor','selection_shift_tv']).to_csv(O/'primary_matched_shifts.csv',index=False)
pd.DataFrame(exclusions,columns=['study','block','focal','competitor','reason']).to_csv(O/'primary_exclusions.csv',index=False)
summary=dict(pool_n=len(pool),pool_sha256=H,shortlist_n=len(short),shortlist_multi_species_n=int((short.n_hits>1).sum()),shortlist_same_portfolio_metadata_n=int((short.same_portfolio_heterospecific_pair_n>0).sum()),screening_note='Title triage; not full text. Metadata species not necessarily focal species.',studies_source_reviewed_n=len(studies),studies_with_fixed_focal=int(studies.focal_in_pool.sum()),studies_with_same_portfolio_heterospecific=int((studies.same_portfolio_heterospecific_n>0).sum()),natural_candidate_sites=len(sites),primary_rows=len(c),eligible_primary_blocks=len(valid),primary_inference='NOT_ESTIMABLE' if not valid else 'LOCAL_DESCRIPTIVE_ONLY',global_phylogenetic_p=None,conspecific_experimental_results=effects,halloy_descriptive=hs.to_dict('records'),marsh2000_descriptive={'observed_variance_mean':.498,'expected_from_male_dispersion':.753,'relative_deficit':1-.498/.753,'source':'Results; 48 arrays, no new inference'},note='Conspecific choice, larval performance, natural site non-detection and external heterospecific experiments are NOT same-structure heterospecific niche displacement.')
(O/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
