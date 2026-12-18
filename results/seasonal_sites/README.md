# Do co-ranging frogs use more distinct nest placements in seasonal climates?

No consistent increase emerged. The negative sign of the congeneric pair estimate also falls within the matched reference. Results describe potential geographic overlap among documented builders, with limited information on local breeding.

## Geographic unit and outcome

We matched 409 of 439 climate-supported builders to the [Jetz and Pyron consensus tree](https://doi.org/10.1038/s41559-018-0515-5). We applied the earlier Rhombophryne and two Japanese Rhacophorus exclusions. Each pair shares at least one historical 0.5° range cell, with valid precipitation in at least 90% of shared cells. Climate is the cosine-latitude weighted mean of GPCP monthly precipitation CV in the intersection (12 monthly climatological totals, 2010–2021, native 2.5° resolution). Range cells are proxies for possible sympatry. The climate does not measure hydroperiod or rainfall at a nest.

The response is Jaccard dissimilarity of documented placement sets, from 0 to 1. We removed the nonconstruction placeholder, merged floating foam and bubbles, merged burrows and depressions across materials within each respective placement, and pooled constructed leaves with leaf/branch placement. A species has the same recorded set throughout its range.

## Results per 0.1 increase in CV

| Comparison | Species | Pairs | Adjusted slope | Genus shuffle upper tail | Closely related swap upper tail |
|---|---:|---:|---:|---:|---:|
| All family combinations | 387 | 4,248 | −.0041 | .641 | .641 |
| Within family | 363 | 2,114 | −.0029 | .607 | .495 |
| Within genus | 325 | 807 | −.0129 | .874 | .648 |
| Five variable genera | 125 | 460 | −.0168 | .853 | .642 |
| Within genus, ≥2 precipitation pixels | 217 | 468 | −.0129 | .813 | .666 |
| Within genus, nearby voucher records | 55 | 113 | −.0158 | .709 | .798 |

The within-genus adjusted estimate varied from −.0164 to −.0085 after removing individual genera and from −.0181 to −.0090 after removing individual geographic blocks. Its lower tails were .126 and .352. Only five of 32 genera varied in dissimilarity among overlapping pairs. Voucher support comes from the [prior five-genus analysis](../local_breeding/README.md) and means two specimen localities lie within 10 km somewhere in the ranges. Climate still comes from the mapped intersection.

Giving each of 560 climate pixels equal weight yielded −.0054 without and +.0075 with geographic block effects (matched upper tails .607 and .596). Each dyad enters once per shared pixel. The same species assignment applies across all pixels. The change in sign cautions against interpreting the negative estimate as convergence.

## Controls and references

Equal pair weights and fixed effects for the unordered family combination, family, or genus as appropriate. Adjusted models include log(1 + patristic distance), log annual rainfall, absolute latitude, log shared cell count and range Jaccard. Regional models add dominant 20° block and species models also include additive species effects. Grid models use pixel climate and absolute latitude, genus, tree distance and range Jaccard with optional pixel block. The tree is a single consensus with some inferred placements. Distance and restricted swaps give partial phylogenetic control.

Each reference has 4,999 random assignments plus observed, including ties. One shuffles complete site repertoires within genera. The other greedily pairs unused congeners by increasing tree distance and flips labels with probability one half. Only 16 pairs have different sets. The column prefix sister denotes these nearest available matches, which need not be sister taxa. Both references retain the global species pool even in subsets, so subgroup tails compare against the full within-genus repertoire pool. These are directional, exploratory reference tests. They do not exclude competition at individual ponds.

[Estimates](summary.csv) · [Deletion checks](deletions.csv) · [Equal-pixel estimates](grid.csv) · [Pixel summaries](pixels.csv)

## Reproduction

Use the [v0.4 inputs](../displacement/README.md), plus native_rainfall_cells.csv from artifact 15469991479 renamed climate.csv, and main.csv in local/ from [v0.5](../local_breeding/README.md). Run `OPENBLAS_NUM_THREADS=1 python scripts/seasonal_sites.py` with NumPy and pandas. The script also generates pairs.csv locally. Input artifacts may expire.
