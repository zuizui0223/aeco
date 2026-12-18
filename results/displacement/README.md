# Character displacement in anuran reproductive structures

## Finding

Geographic overlap predicts greater structural dissimilarity under some definitions of overlap. The evidence is sensitive to both the denominator and the randomization. Retain this as an exploratory result. A species-level comparison cannot distinguish divergence in sympatry from sorting of already divergent species, historical biogeography or sampling.

## Data and estimand

We used historical half-degree rasterSp cells, the [Jetz and Pyron consensus tree](https://vertlife.org/files_20170703/) ([study](https://doi.org/10.1038/s41559-018-0515-5)), and the frozen V3.5 range averages for annual precipitation and monthly rainfall CV. We matched 409 of 439 rain-supported builders by exact species name after replacing underscores. A single consensus tree includes taxonomically placed tips and does not propagate phylogenetic uncertainty. We applied the earlier exclusion list (Rhombophryne and two Japanese Rhacophorus), dropped the nonconstruction placeholder and required at least four species, variation in structural dissimilarity and both overlapping and nonoverlapping pairs per genus. This selects informative genera and cannot estimate the prevalence of displacement across all frogs.

Five genera in two families contributed 133 species and 2,749 pairs, including 460 sharing at least one cell. The response is one minus the Jaccard similarity of the two sets of documented structures. Each species has one fixed repertoire across its range. Raw mean dissimilarity was greater for overlapping pairs in all five genera. Pairs share species and genera share ancestry.

## Estimates

Each genus receives equal total weight. We project the complete dyads within each genus off additive species effects and regress residualized dissimilarity on residualized predictors. Controls are log(1 + patristic distance), absolute log annual rainfall difference, absolute rainfall CV difference, log(1 + centroid distance in km) and absolute log range-cell count difference. Centroids average unit vectors over occupied cells. Geographic overlap uses cell counts. Slopes are in dissimilarity units per unit of each predictor.

| Overlap measure | Slope | Within genus | Tree pairs | Tree + rain pairs | Caliper |
|---|---:|---:|---:|---:|---:|
| Intersection / smaller range | .0091 | .4244 | .1025 | .3984 | .2524 |
| Any shared cell | .0664 | .0354 | .1469 | .0513 | .0215 |
| At least two shared cells | .0611 | .0412 | .2019 | .1368 | .0493 |
| Intersection / union | .1993 | .1112 | .0085 | .0110 | .0029 |
| Contact step in joint model | .0610 | .0532 | .2341 | .1014 | .0229 |
| Intersection / union slope in joint model | .1636 | .1730 | .0116 | .0094 | .0039 |

Last four columns give one-sided upper reference tails. The final two rows fit contact and Jaccard together. The latter slope is .1736 for Leptodactylidae and .0412 for Rhacophoridae when fitted separately. A small range entirely inside a much larger range scores 1 on the first measure but can approach 0 on the fourth. The signal is strongest for mutual overlap. The initial smaller-range measure does not support a general displacement prediction. The joint model was added after examining individual measures. Multiple correlated specifications were explored without multiplicity correction.

In the contact plus Jaccard model, tree distance (+.0454), rainfall difference (−.0523) and seasonality difference (−.0028) gave two-sided within-genus shuffle tails .2112, .3188 and .9812. These compare coefficients to a common random-label null, not individual causal tests. Neither lineage constraint nor environmental selection is identified. The sample excludes invariant genera and the rainfall variables cannot represent nest microclimate or other environmental filters.

## Randomization and validation

Whole species repertoires move together across every dyad involving a species. The unrestricted comparison uses 4,999 within-genus shuffles plus the observed assignment. For restricted comparisons, order within-genus pairs by summed squared percentile ranks of tree distance alone or tree distance plus both rainfall differences. Greedily retain disjoint pairs in ascending order. The caliper additionally requires every rank to be at or below the median. Matching is approximate and can leave distant pairs. Only 16 of 65 tree pairs, 17 of 65 joint pairs and 11 of 45 caliper pairs differ in repertoire. Enumerate every effective swap assignment (65,536, 131,072 and 2,048 respectively), including the observed state. Exact enumeration assumes exchangeability within the chosen pairs. The small number of informative switches limits generalization. Null means can differ from zero. Intervals in swaps.csv describe reference distributions. The restricted tails for matching covariates should not be used to infer selection.

[Group support](groups.csv) · [Nested models and leave-one-group-out ranges](fits.csv) · [Shuffle and swap references](swaps.csv) · [Marginal associations](marginal.csv)

## Reproduction

Use [run 50233265901](https://github.com/zuizui0223/aeco/actions/runs/50233265901) artifact 17197324771 (ZIP SHA256 dd47c82f5f97eeec31fc9e37b6a6672b0dae025c12a5edb7ca0cbecc366348a6). Extract cells.csv.gz and consensus.tre at repository root. Save species_rainfall.csv from [run 46615284680](https://github.com/zuizui0223/aeco/actions/runs/46615284680) artifact 15469991479 as rain.csv there. Run `OPENBLAS_NUM_THREADS=1 python scripts/displacement.py` with NumPy and pandas. The input workflow generated the tree and cells. The statistical analysis was executed locally. The script verifies the climate and tree digests, species-effect projections and agreement with direct regression for the three principal overlap coefficients. The archived inputs may expire.

A direct test requires population-specific phenotypes in sympatry and allopatry for the same species, local breeding overlap and replicated environmental matching. No claim of competition-driven evolution follows from these data.
