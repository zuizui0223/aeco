# Does wetland heterogeneity predict divergence in frog nest placement?

There is no general positive relationship at the scale of overlapping ranges. Holding log wetland area and the other model covariates constant, the congeneric estimate for eight-class diversity was slightly negative. It remained negative when dropping each genus (−.0058 to −.0013) or each dominant region (−.0061 to −.00007). Its magnitude was unexceptional under the matched reference. Spatial arrangement changed sign across omissions.

| Comparison | Diversity pairs | Slope | Matched upper tail | Arrangement pairs | Slope | Matched upper tail |
|---|---:|---:|---:|---:|---:|---:|
| Global | 4248 | −.0004 | .559 | 2493 | −.0156 | .743 |
| Within family | 2114 | −.0050 | .467 | 1172 | −.0271 | .902 |
| Within genus | 807 | −.0040 | .226 | 441 | −.0022 | .393 |
| Five variable genera | 460 | −.0080 | .141 | 302 | −.0021 | .441 |
| Voucher subset | 113 | +.0617 | .086 | 105 | −.0004 | .461 |

## Voucher sensitivity

A subset of 55 species in five genera has at least one pair of preserved specimen localities within 10 km for each included dyad. This criterion is independent of collection year. The habitat measure still covers the entire range intersection. Neither close specimen records nor the absence of such records identifies actual interaction.

Eight-class diversity gave a positive coefficient in this subset. The upper tail was .086 in the base model, .016 with regional intercepts, and .359 after also including species effects. The corresponding unrestricted tails were .140, .199 and .268. Three-class diversity gave .039, .027 and .242 in the matched comparison. This subset was investigated further after inspecting the 60 specifications.

The voucher subset involves 1,024 matched assignments after dropping swaps outside that subset. Regional slopes stayed positive after dropping any genus or block. Removing Leptodactylus reduced 113 pairs to 49 and left 32 assignments. The regional slope remained positive (+.0449), but its upper tail rose to .875. Species-adjusted slopes changed sign across genus omissions. Removing block 63 left 36 pairs and no estimable species-adjusted diversity contrast. Blank entries indicate insufficient residual variation. The positive association is exploratory and does not establish a general effect.

## How to interpret the tests

The response is Jaccard dissimilarity between species' documented nest placement sets. One row represents a pair of overlapping historical ranges. Wetland measurements come from [GLWD v2](https://doi.org/10.6084/m9.figshare.28519994), Lehner et al. (2025), CC BY 4.0, aggregated as in [v0.8](../wetland_sites/README.md).

* **div** is 1 − sum of squared shares of the eight selected wetland classes in the intersection. Coarse diversity combines these into seasonal river flooding, ephemeral wetlands and permanent-water proxies. Entropy uses natural logarithms of the eight shares.
* **mix** compares the average squared Euclidean distance between the eight-class compositions of adjacent wetland-bearing 0.5° cells to the average across all distinct cells in the same intersection. The ratio minus one is positive when neighbours differ more than expected after rearranging those cells. We require four or more edge-sharing links and a nonzero denominator. This measures regional arrangement. It cannot resolve pond spacing.
* Slopes are changes in placement dissimilarity per 0.1 predictor units. Models adjust for log selected wetland hectares, log shared range cell count, phylogenetic distance, rainfall amount and seasonality, latitude, range overlap and the relevant taxonomic intercepts. The arrangement models also include class diversity and log edge count. Regional models add a dominant 20° block. Species models additionally include additive species effects.
* Whole placement sets move together for each species. The unrestricted reference uses 4,999 within-genus shuffles plus the observed assignment. The restricted reference enumerates every assignment for 16 disjoint nearest-available congeneric pairs with differing placements. The reference pool is shared across subsets. Upper tails test positive associations and include ties. Lower tails are exploratory. These are correlated tests without multiplicity correction.
* Neither mapped overlap nor a nearby specimen pair confirms use of the same breeding pond. The data cannot identify competition-driven evolutionary change. The comparison is conditional on documented structure builders.

## Reproduction

[Verified Actions run](https://github.com/zuizui0223/aeco/actions/runs/50553939468), artifact 17335872723, ZIP SHA256 9c78eab6722f92cb26c1daf9ad7857c8eee8e57733138a2f7e3b71fd227cba31. Compared to run 50553762115 the 60 model slopes agreed within 1.1e-12 and all reference tails matched. The [workflow](../../.github/workflows/wetland_mosaic.yml) uses archived inputs that can expire. For local replay follow [v0.8](../wetland_sites/README.md) and run `OPENBLAS_NUM_THREADS=1 python scripts/wetland_mosaic.py`.

[Models](summary.csv) · [Congeneric omissions](omissions.csv) · [Voucher checks](voucher_checks.csv)
