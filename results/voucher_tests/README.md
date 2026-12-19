# Local wetland diversity and nest placement in congeneric frogs

No radius showed consistent evidence for greater placement dissimilarity than expected under phylogenetically restricted swaps. This limits the interpretation of the earlier range-wide voucher association.

| Buffer radius | Species | Wet pairs / eligible | Observed slope | Matched mean | Upper tail |
|---|---:|---:|---:|---:|---:|
| 1 km | 44 | 84 / 113 | −.0261 | −.0013 | .7813 |
| 5 km | 55 | 112 / 113 | +.0199 | +.0229 | .5977 |
| 10 km | 55 | 113 / 113 | +.0182 | +.0205 | .5156 |

Restricting to the same 84 pairs gave upper tails .781, .438 and .461. Matching specimen separation to the radius gave .773, .488 and .516. Requiring reported errors within the radius yielded only 8 wet pairs at 1 km (unestimable), 32 at 5 km (.469) and 42 at 10 km (.156). Removing any one genus preserved the sign at each radius in the base model. Requiring two wet locations per species changed the 5 and 10 km slopes to negative. The only upper tail below .05 among 88 estimable specifications was the common-pair three-class comparison at 5 km (.0469). Its tail rose to .133 with regional adjustment and .922 with species effects.

## Methods and scope

We used the [v0.9](../wetland_mosaic/README.md) set of 113 congeneric pairs with overlapping ranges and preserved specimens within 10 km, [GBIF](https://doi.org/10.15468/dl.gv57xr) and [GLWD v2](https://doi.org/10.6084/m9.figshare.28519994) by Lehner et al. (2025), CC BY 4.0. The specimen and wetland archives were checked against the previous digests. No raw coordinates are included.

At each unique species location having a counterpart within the distance limit, sum area of each of eight mapped wetland classes within the great-circle disk. Use 25 subpoints per native 15 arc-second pixel to approximate boundary coverage assuming uniform within-pixel distribution of class area. These subpoints do not increase source resolution. Calculate 1 minus the sum of squared class shares at each location with mapped water, average within each species, then equally across both species. Three-class sensitivity groups riverine flooding, ephemeral wetlands and permanent-water proxies. Retain pairs with at least one wet location on each side. Mean hectares include zero-water buffers. The response is species-level Jaccard dissimilarity in nest placement.

The main screen inherits the 50 km maximum recorded uncertainty and retains unreported uncertainty. The precise screen requires reported uncertainty no greater than the radius, using the best reported precision at each unique species coordinate. Aligned screens set the maximum between-species distance equal to the buffer radius. Common uses pairs with wet buffers for both species at every radius. Replicated requires two wet locations per species. Nearby specimens can differ in collection year and may represent the same collection event or overlapping buffers.

Base models control for genus, log(1 + local wetland hectares), log mean location count, log(1 + phylogenetic distance), range-intersection rainfall and seasonality, latitude, log shared range size and range Jaccard. Regional and species models add dominant range block and then additive species effects. Slopes are per 0.1 diversity units. Upper tails test positive associations, including ties. Enumerate swaps affecting the subset among the same disjoint nearest available congeneric pairs as v0.9. The unrestricted comparison uses 4,999 whole-repertoire shuffles within genera plus observed. Subsets retain the original assignment pool. Blank estimates have negligible residual predictor variation or fewer than five residual degrees of freedom. The radii and sensitivity models are dependent exploratory tests. No direct measurements of breeding, competition or within-species evolution are available.


## Reproduction

[Successful GitHub Actions run 50555926072](https://github.com/zuizui0223/aeco/actions/runs/50555926072), analysis commit 31ed2e29583507f4ede2676a8e2d87ffe4046301. The workflow downloads prior inputs that may expire. Direct GLWD extraction uses the native class rasters. The old coarse wetland grids are not used. Archive SHA256 values verified locally.

- local-areas 17336687675, 7025abd3a91f7d5474e23e7f246d48ed793e36ed68220c852d5593fd3f29e141
- voucher-tests 17337615288, 05675a7512a7fe59258153b5b91f70fedfa5709a8dba2b8a4eb3cc1acc16e10a

A local check refit the three main coefficients using direct least squares and enumerated all 65,536 global matched assignments. Maximum slope discrepancy was below 4e-14 and the upper tails agreed exactly. Run scripts/verify_voucher_tests.py from the repository root with the baseline inputs, local-areas extracted to buffers/ and voucher-tests extracted to tests/.

[Support](support.csv) · [Models](summary.csv) · [Genus omissions](deletions.csv) · [Workflow](../../.github/workflows/voucher_buffers.yml)
