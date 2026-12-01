#!/usr/bin/env python3
"""V3.1 macroecology of documented external reproductive structures.
Historical range occupancy, never observed structure abundance, accessibility, or recipients."""
import hashlib,json,math
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.stats import spearmanr
import pyproj
from global_range_v1_4 import read_ranges,PROVENANCE,names
OUT=Path("results/v3.1");OUT.mkdir(parents=True,exist_ok=True)
RNG_SEED=20261201
N_PERM=499
# Derived from egg-placement and nest-type clauses of Nunes-de-Almeida et al. 2021 S2.
# Foam itself is an external produced structure, regardless of construction of its substrate.
# Mode 8,9 depression and mode14 chamber explicitly not assumed constructed.
# For strict foam categories, ground and preexisting cavities remain present but are not labeled exposed.
TYPES={
"nonfroth_constructed_burrow":[10,38,39,40,41,42,43],
"nonfroth_constructed_depression":[11,12],
"nonfroth_constructed_subaquatic_chamber":[18],
"nonfroth_constructed_leaf":[36,37],
"foam_floating":[44,45],
"foam_container":[46,56],
"foam_depression":[47,48,49,50],
"foam_leaf_branch":[51,52,53,54,55],
"foam_burrow":[57,62,63,64],
"foam_ground":[58,59],
"foam_insect_mound":[60],
"foam_constructed_leaf":[61],
"bubble_floating":[65]}
LABELS=["no_documented_external_construction"]+list(TYPES)
MAP={m:i for i,k in enumerate(LABELS) if i for m in TYPES[k]}
assert len(MAP)==sum(map(len,TYPES.values()))
TR=pyproj.Transformer.from_crs(4326,6933,always_xy=True)
INV=pyproj.Transformer.from_crs(6933,4326,always_xy=True)
def dump(p,o):Path(p).write_text(json.dumps(o,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
def weighted_mean(a,idx,n):
    return np.bincount(idx,weights=a,minlength=n)/np.bincount(idx,minlength=n)
def block_mean(x,b):
    idx,inv=np.unique(b,return_inverse=True);return float(weighted_mean(x,inv,len(idx)).mean())
def stat(x):
    # Built repertoire richness, effective structural states incl nonconstructed,
    # and fractional species portfolios with documented built forms.
    return np.column_stack([(x[:,1:]>1e-12).sum(1),1/(x*x).sum(1),x[:,1:].sum(1)])
def bc(x,i,j):return .5*np.abs(x[i]-x[j]).sum(1)
def pools(df,scheme):
    if scheme=="global":groups=[np.arange(len(df))]
    else:
        k=["family_as_used"] if scheme=="family" else ["family_as_used","range_bin"]
        groups=[np.array(v) for v in df.groupby(k,sort=True).indices.values()]
    return groups
def shuff(rng,g,portfolio):
    o=np.arange(len(portfolio))
    for q in g:
        if len(q)>1:o[q]=rng.permutation(q)
    return portfolio[o]
def portfolio_frame():
    frozen=Path("scratch/v3.0_traits/nunes2021_traits.csv")
    s=hashlib.sha256(frozen.read_bytes()).hexdigest()
    assert s=="dbf2eff9d9f4a476dcaef3c1a5c2f00e05859a93b14e582cde9e26630af0af43"
    t=pd.read_csv(frozen,dtype=str,keep_default_na=False)
    t["species"]=names(t.species_as_used)
    t=t.loc[~t.species.duplicated(keep=False)].copy()
    assert len(t)==2010 and t.trait_class.str.startswith("froth_").sum()==253
    d,_=read_ranges();d=d[d.y.between(-86,86)]
    t=t[t.species.isin(set(d.species))].sort_values("species").reset_index(drop=True)
    assert len(t)==1698
    t["range_native_n"]=t.species.map(d.groupby("species").size())
    t["range_bin"]=np.floor(np.log10(t.range_native_n)).astype(int)
    mat=np.zeros((len(t),len(LABELS)),dtype=float)
    strict=np.zeros(len(t),dtype=float)
    for i,r in t.iterrows():
        ms={int(m) for m in r.modes.split(";") if m}
        assert ms and min(ms)>=1 and max(ms)<=74 and not r.unusual_markers
        # Deduplicate architecture states before weighting: same material/placement with
        # different larval nutrition is one external structural state.
        cats={MAP.get(m,0) for m in ms};mat[i,list(cats)]=1/len(cats)
        strict[i]=float(any(m in (44,45,51,52,53,54,55) for m in ms))
    assert np.allclose(mat.sum(1),1)
    # No synthetic species observations; original taxonomic and range memberships fixed.
    t["strict_foam_any_mode"]=strict
    t["documented_construction_any"]=np.any(mat[:,1:]>0,axis=1)
    t["portfolio"]=";".join([]) # replace below with observed labels
    t["portfolio"]=[";".join(np.array(LABELS)[x>0]) for x in mat]
    t[["species","family_as_used","modes","range_native_n","range_bin","portfolio","documented_construction_any","strict_foam_any_mode"]].to_csv(OUT/"species_portfolios.csv",index=False)
    dump(OUT/"architecture_crosswalk.json",{"source":"Nunes-de-Almeida et al. 2021, supplementary S2, pp IV-IX","source_url":"https://www.salamandra-journal.com/SuppData/Nunes-de-Almeida_et_al-1470-SI.pdf","categories":{k:v for k,v in TYPES.items()},"no_documented_external_construction_modes":[m for m in range(1,75) if m not in MAP],"interpretation":"Conservative mapping of explicitly constructed nonfroth structures, froth material and bubble films; remaining modes not evidence of biological absence. Categories are analyst-derived, not measured functional distances or quantities. Distinct modes with same structure collapsed. Fractional equal weighting across distinct states; no reproductive frequency."})
    return t,d,mat,strict,s
def grids(d,t,mat,strict,scale):
    x,y=TR.transform(d.x.to_numpy(),d.y.to_numpy())
    a=d[["species"]].copy();a["ix"]=np.floor(x/(scale*1000)).astype(int);a["iy"]=np.floor(y/(scale*1000)).astype(int)
    a=a.drop_duplicates();known=a.merge(t[["species"]].assign(si=np.arange(len(t))),on="species",validate="many_to_one")
    alln=a.groupby(["ix","iy"]).size().rename("all_range_species")
    g=known.groupby(["ix","iy"]).size().rename("known_species").to_frame().join(alln).reset_index()
    g=g[g.known_species>=5].sort_values(["ix","iy"]).reset_index(drop=True)
    g["coverage"]=g.known_species/g.all_range_species
    g["lon"],g["lat"]=INV.transform((g.ix+.5)*scale*1000,(g.iy+.5)*scale*1000)
    g["block"]=(np.floor((g.lon+180)/30).astype(int).astype(str)+"_"+np.floor((g.lat+90)/20).astype(int).astype(str))
    g["gi"]=np.arange(len(g))
    w=known.merge(g[["ix","iy","gi"]],on=["ix","iy"],validate="many_to_one")
    A=csr_matrix((np.ones(len(w)),(w.gi,w.si)),shape=(len(g),len(t)))
    n=np.asarray(A.sum(axis=1)).ravel()
    assert np.array_equal(n,g.known_species.to_numpy())
    P=(A@mat)/n[:,None];obs=stat(P)
    for i,k in enumerate(["architecture_richness","effective_states","constructed_fraction"]):g[k]=obs[:,i]
    g["strict_foam_potential_fraction"]=(A@strict)/n
    for i,k in enumerate(LABELS):g["state_"+k]=P[:,i]
    # Every undirected 4-neighbor pair once; exclude across coarse blocks.
    by={(r.ix,r.iy):i for i,r in g.iterrows()};pairs=[]
    for (ix,iy),i in by.items():
        for key in ((ix+1,iy),(ix,iy+1)):
            j=by.get(key)
            if j is not None and g.block.iat[i]==g.block.iat[j]:pairs.append((i,j))
    pair=np.array(pairs);ii,jj=pair[:,0],pair[:,1]
    shared=np.asarray(A[ii].multiply(A[jj]).sum(axis=1)).ravel()
    jacc=1-shared/(n[ii]+n[jj]-shared)
    b=g.block.to_numpy()[ii];high=jacc>=.5
    equal=n[ii]==n[jj];pair_b=bc(P,ii,jj)
    # Fixed subsets of cells and pairs independent of architectural trait labels.
    subsets={"all":np.ones(len(g),dtype=bool),"coverage50":g.coverage.to_numpy()>=.5,"coverage75":g.coverage.to_numpy()>=.75}
    psets={"all":np.ones(len(ii),dtype=bool),"high_tax_turnover":high,"equal_richness":equal}
    pdesc={}
    for k,m in psets.items():
        if m.any():pdesc[k]={"n_pairs":int(m.sum()),"n_blocks":len(set(b[m])),"mean_taxonomic_jaccard":float(jacc[m].mean()),"mean_architecture_BC":float(pair_b[m].mean()),"block_balanced_architecture_BC":block_mean(pair_b[m],b[m])}
    def scalar(st,pb):
        return np.array([block_mean(st[:,j][m],g.block.to_numpy()[m]) for k,m in subsets.items() if m.any() for j in range(3)]+[block_mean(pb[m],b[m]) for k,m in psets.items() if m.any()])
    names_stat=[k+"_"+s for k,m in subsets.items() if m.any() for s in ("architecture_richness","effective_states","constructed_fraction")]+["beta_"+k for k,m in psets.items() if m.any()]
    observed=scalar(obs,pair_b)
    reports={}
    for scheme in ("global","family","family_range"):
        groups=pools(t,scheme)
        rng=np.random.default_rng(RNG_SEED+scale+{"global":1,"family":2,"family_range":3}[scheme])
        sm=np.zeros_like(obs);sq=np.zeros_like(obs);hi=np.zeros_like(obs,dtype=int);lo=np.zeros_like(obs,dtype=int)
        v=np.zeros((N_PERM,len(observed)))
        for i in range(N_PERM):
            q=(A@shuff(rng,groups,mat))/n[:,None];st=stat(q);pb=bc(q,ii,jj)
            sm+=st;sq+=st**2;hi+=(st>=obs-1e-12);lo+=(st<=obs+1e-12)
            v[i]=scalar(st,pb)
        mu=sm/N_PERM;sd=np.sqrt(np.maximum(sq/N_PERM-mu**2,0))
        for j,k in enumerate(["architecture_richness","effective_states","constructed_fraction"]):
            g[scheme+"_expected_"+k]=mu[:,j];g[scheme+"_delta_"+k]=obs[:,j]-mu[:,j]
            g[scheme+"_ses_"+k]=np.divide(obs[:,j]-mu[:,j],sd[:,j],out=np.full(len(g),np.nan),where=sd[:,j]>1e-8)
        rows=[]
        for j,k in enumerate(names_stat):
            a=v[:,j];o=observed[j]
            rows.append({"metric":k,"observed":float(o),"null_mean":float(a.mean()),"delta":float(o-a.mean()),"null_interval_95":np.quantile(a,[.025,.975]).tolist(),"p_lower":float((1+sum(a<=o+1e-12))/(N_PERM+1)),"p_upper":float((1+sum(a>=o-1e-12))/(N_PERM+1))})
        reports[scheme]={"n_permutations":N_PERM,"n_strata":len(groups),"species_in_non_singleton_strata":sum(len(q) for q in groups if len(q)>1),"species_in_trait_variable_strata":sum(len(q) for q in groups if len(np.unique(mat[q],axis=0))>1),"block_balanced_statistics":rows,
            "local_excess_richness":int(np.sum(obs[:,0]>mu[:,0]+1e-12)),"local_deficit_richness":int(np.sum(obs[:,0]<mu[:,0]-1e-12)),"local_richness_tail_high_count":int(np.sum((1+hi[:,0])/(N_PERM+1)<=.025)),"local_richness_tail_low_count":int(np.sum((1+lo[:,0])/(N_PERM+1)<=.025))}
        print("NULL_FINISHED",scale,scheme,flush=True)
    def hot(q):
        # Top decile includes ties; no arbitrary selection among equal richness.
        a=q.known_species>=q.known_species.quantile(.9);b=q.architecture_richness>=q.architecture_richness.quantile(.9)
        c=q.effective_states>=q.effective_states.quantile(.9)
        return {"n_cells":len(q),"known_species_hotspot_threshold":float(q.known_species.quantile(.9)),"structure_richness_hotspot_threshold":float(q.architecture_richness.quantile(.9)),
          "species_hotspots":int(a.sum()),"structure_richness_hotspots":int(b.sum()),"shared_hotspots":int((a&b).sum()),"jaccard_richness":float((a&b).sum()/(a|b).sum()),
          "effective_states_hotspots":int(c.sum()),"shared_species_effective_hotspots":int((a&c).sum()),"jaccard_effective":float((a&c).sum()/(a|c).sum()),
          "rho_richness_vs_structure":float(spearmanr(q.known_species,q.architecture_richness).statistic),"rho_richness_vs_effective":float(spearmanr(q.known_species,q.effective_states).statistic)}
    g.drop(columns="gi").to_csv(OUT/f"architecture_grid_{scale}km.csv",index=False)
    pd.DataFrame({"ix_i":g.ix.to_numpy()[ii],"iy_i":g.iy.to_numpy()[ii],"ix_j":g.ix.to_numpy()[jj],"iy_j":g.iy.to_numpy()[jj],"block":b,"taxonomic_jaccard":jacc,"structure_bray_curtis":pair_b,"equal_richness":equal}).to_csv(OUT/f"adjacent_pairs_{scale}km.csv",index=False)
    hotspots={k:hot(g[m]) for k,m in subsets.items() if m.sum()>=20}
    return {"n_cells":len(g),"n_blocks":g.block.nunique(),"median_trait_coverage":float(g.coverage.median()),"coverage_cells":{k:int(m.sum()) for k,m in subsets.items()},"hotspots":hotspots,"beta_descriptive":pdesc,"null_models":reports,"n_structure_classes_present":int((P[:,1:].sum(0)>0).sum()),"max_structure_richness":int(obs[:,0].max()),"n_cells_with_any_construction":int((obs[:,0]>0).sum())}
def main():
    t,d,mat,strict,sha=portfolio_frame()
    report={"status":"global_historical_trait_portfolio_null_model","source_csv_sha256":sha,"source_range_provenance":PROVENANCE,"n_matched_species":len(t),"n_species_with_documented_construction":int(t.documented_construction_any.sum()),"n_range_species_total":int(d.species.nunique()),"n_species_by_state":{k:int((mat[:,i]>0).sum()) for i,k in enumerate(LABELS)},"n_species_multistate":int(((mat>0).sum(1)>1).sum()),"n_permutations_per_null":N_PERM,"primary":"200km, family+range-size strata, all >=5 trait-known species, block-balanced architecture richness; beta high-taxonomic-turnover secondary; 100km and coverage strata sensitivity","scales":{}}
    for scale in (200,100):report["scales"][str(scale)]=grids(d,t,mat,strict,scale)
    report["limits"]=["Historical exact-name matched species are not all amphibians; uneven trait coverage and IUCN 2017 range maps.","Architectural states are analyst-derived categorical potential, not abundance, physical area, persistence, optical traits or documented receiver use. Unknown modes not assumed absent; no-construction category means no documented external construction in source modes.","Whole species portfolio shuffled; fixed species occupancy, known richness, range geometry and family composition in family null; family+range order-of-magnitude bins also conserve approximate occupancy distribution, not phylogenetic covariance or climate niches.","Spatial nulls are tests against specified label-exchangeability assumptions, not causal tests. Equal coarse block weighting and high-coverage subset reduce but do not eliminate bias. Grid pair dependence preserved in null via fixed occupancy.","Top deciles include ties; hotspot overlap descriptive. No map cell-wise significance claim; local tails uncorrected. 100 and 200 km not independent replications.","No animal recipient distribution, actual nest counts, visual response, mating or fertilization tested."]
    dump(OUT/"summary.json",report)
    # Compact log with enough data for independent numerical review.
    print("ARCHITECTURE_RESULT "+json.dumps(report,ensure_ascii=False,allow_nan=False),flush=True)
if __name__=="__main__":main()
