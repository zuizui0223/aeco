# Local proximity, breeding overlap and structural divergence

Competition for shared breeding resources could favor divergent structures where breeding overlaps. Pre-existing differences could also enable coexistence or permit simultaneous breeding. We measure opportunity for interaction. Neither resource limitation nor the fitness cost of a competitor was measured.

## Voucher proximity

[GBIF download](https://doi.org/10.15468/dl.gv57xr), frozen V4.3.2 archive digest and filters. Unique coordinates for preserved specimens across years, retaining unknown uncertainty or reported uncertainty up to 50 km. Of 549 within-genus pairs in five informative genera (72 species), 126 have records within 10 km. The adjusted difference in structural Jaccard dissimilarity is +0.0982 (within-genus upper tail .0146, phylogeny and rainfall matched .1682). Requiring known uncertainty leaves 307 pairs and +0.0315 (.1104 matched). Known uncertainty can still exceed the radius. Records may come from different years. No nearby record is inconclusive about absence.

[Tests](tests.csv) include binary proximity and the mean of the two fractions of unique localities within radius of the other species. For at least three localities per species, the fraction slope at 10 km is +.2166 (.0107 matched, .0670 unrestricted). This sensitivity depends on coverage and radius. Equal genus weights, additive species effects, controls for absolute log locality count difference and the [v0.4](../displacement/README.md) spatial, phylogenetic, rainfall and range Jaccard predictors. Within-genus shuffles use 4,999 draws plus observed. Matched swaps enumerate all assignments among disjoint pairs greedily matched on tree and rainfall ranks as in v0.4.

## Breeding opportunity

[Forti et al. 2022 Table S2](https://doi.org/10.5281/zenodo.6811407), CC BY 4.0, [paper](https://doi.org/10.1111/ddi.13610). 105 complete positive reports across 23 matched species and 33 citation keys. Union of marked months per species across reports, Jaccard overlap between species. Unmarked months lack confirmed breeding evidence. The cross-region interaction between 10 km proximity and calendar overlap is +.1539 (22 species, 119 pairs, two genera, 64 effective assignments, upper tail .7344). The locality fraction interaction is negative (−.5838, .7812). Every pair in this analysis shares some reported months. The interaction tests variation in overlap intensity with limited support.

## Within shared literature localities

Matched citation, state and municipality, pooling marked months per species within each key. No usable congeneric pair matched at the same parsed coordinates. 81 pair reports across 24 citation keys. Only three reports have no shared breeding month, all from one citation. Retain 14 citation × municipality × genus blocks with variation in month overlap. Equal total weight per block, block intercepts, 4,999 unrestricted whole-repertoire permutations within genus shared across repeated reports plus observed. [Results](direct.csv) show the slope per unit of breeding-month Jaccard and upper tails.

| Sample | Pairs | Block only | Plus phylogeny, rainfall, spatial and range controls | Plus additive species effects |
|---|---:|---:|---:|---:|
| 15 species, 70 reports | 32 | .306 (.1982) | .644 (.0208) | .365 (.0946) |
| Nearby vouchers somewhere in range, 67 reports | 29 | .279 (.2352) | .556 (.0456) | .268 (.1358) |

Voucher proximity is not necessarily in the municipality reporting breeding. Omitting each citation in turn yielded species-adjusted slopes .207–.712 (upper tails .0162–.1868). Omitting the only source with zero overlap gives the strongest slope. These checks are exploratory, without multiplicity correction. The global label null does not isolate a single partial coefficient. Shared months and municipality are weaker evidence than simultaneous use of a pond. Species-level traits cannot establish evolutionary change between sympatry and allopatry.

## Replay

Extract [run 50252095505](https://github.com/zuizui0223/aeco/actions/runs/50252095505) artifact 17206876140 (SHA256 3919e85d9f38e19b4fb79d8221b0c3eba34ba9d9d6e67ac45663c8858d90bda8) into local/ alongside v0.4 root inputs. Run python scripts/local_test.py followed by python scripts/local_calendar_support.py with pandas and NumPy. GitHub Actions prepared inputs and the analyses ran locally. [Support](support.csv) counts citation × municipality blocks before splitting by genus. [Matched reports](local_calendars.csv) use hashed study and municipality keys.
