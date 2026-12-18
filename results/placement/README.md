# Does nest placement predict synchrony beyond seasonal opportunity?

The earlier positive relationship is sensitive to the calendar null. There is insufficient evidence for competition-driven displacement. Shared seasonality and calendar breadth remain plausible explanations. Local changes in nest placement were never measured.

## Replaying the original statistic

The 14 citation × municipality × genus groups contain 15 species, 32 pairs and 70 reports. All build foam nests. All 12 groups with variation in placement belong to Leptodactylus. The other two groups have invariant placement. Each group has equal total weight. We refit the original regression of placement dissimilarity on breeding-month Jaccard overlap after controlling for group, patristic distance, rainfall, seasonality, centroid distance, range-size difference and range overlap. Species models also remove additive species effects.

| Sample | Adjustment | Observed slope | Circular upper tail | Fixed-margin mean | Fixed-margin upper tail |
|---|---|---:|---:|---:|---:|
| All | Geographic, environmental and phylogenetic | .6445 | .0077 | .7851 | .8716 |
| All | Also species | .3651 | .1116 | .5120 | .7459 |
| Voucher proximity | Geographic, environmental and phylogenetic | .5565 | .0143 | .7267 | .9092 |
| Voucher proximity | Also species | .2678 | .1603 | .4156 | .7727 |

The [earlier test](../local_breeding/README.md) shuffled species repertoires. This analysis fixes repertoires and randomizes reported breeding months independently within groups. Each reference uses 9,999 draws plus observed, with ties included. Circular shifts preserve each species' month count and sequence, including gaps, but break shared seasonal peaks. Fixed margins preserve each species' month count and each month's number of reporting species within the group. They allow fragmentation. These are complementary tests, not nested controls. A positive slope is compatible with the observed margins. The tests cannot establish that rainfall caused the pattern.

For fixed margins, count binary completions recursively and sample each next column proportional to the remaining count. Check both margins of every draw and recover all observed overlaps. Only five groups permit any pair overlap to change, and only four also vary in placement. The limited conditional variation restricts power. Voucher proximity indicates records within 10 km somewhere in the range, independent of the breeding municipality. No direct pond-level contact is established.

## Which placement differs?

The secondary regression reverses the response to ask how much breeding overlap changes with placement. Split structural Jaccard dissimilarity into an indicator of burrow versus other placements and the remaining dissimilarity among nonburrow repertoires. The latter includes floating and depression sites. Both components enter jointly. No burrow species here also uses another recorded placement. With species effects, burrow contrast +.1073 (upper tail .2319), remaining contrast +.2371 (.1088). Neither shows clear excess synchrony under fixed margins. These are descriptive hypotheses about placement, without measures of resource supply or fitness.

[Original direction](replay.csv) · [Group support](blocks.csv) · [Secondary regressions](tests.csv)

Follow [v0.5 input instructions](../local_breeding/README.md) and run `OPENBLAS_NUM_THREADS=1 python scripts/placement_calendar.py` from the repository root. The v0.5 matched reports are read from the repository. Secondary omission checks subset the original group randomizations without rebuilding margins. Repeated species across studies may share phenology. No multiplicity adjustment. All analyses are exploratory.
