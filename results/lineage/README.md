# Which lineages carry the geographic contrast?

Two different patterns account for much of the sensitivity. Leptodactylus has strong leverage in its own occupied cells, whereas the effect of removing Rhombophryne is almost entirely outside its mapped occupancy. Removing a lineage changes the comparison pool even in cells where it is absent.

Define D as expected richness under random subdivisions minus expected richness under geographic subdivisions, in structural types per cell with equal block weights. Positive D means fewer types expected under geographic grouping. This reverses the manuscript's sign for ease of reading. Loss = D before removal minus D after removal. Nested and interacting effects cannot be added or interpreted as causal shares.

| Removed | Builders | D remaining 200 km | D remaining 100 km |
|---|---:|---:|---:|
| None | 0 | .11617 | .08869 |
| Microhylidae | 126 | .04805 | .04214 |
| Leptodactylidae | 63 | .05991 | .03236 |
| Rhombophryne | 29 | .05561 | .04818 |
| Leptodactylus | 19 | .06096 | .03044 |
| Both focal genera | 48 | .00007 | −.01032 |
| Branch 6992 | 26 | .05978 | .03229 |

## Geography and placement

* Eighteen of 19 Leptodactylus species have their dominant range in the 60° W–0°, 30° S–0° bin. At 200 km, .05200 of the .05521 loss falls inside cells occupied by this genus. The largest block contribution is .02434 in 60–30° W, 30–10° S. Across blocks, foam in burrows (.02610) and insect mounds (.02686) dominate the change in expected richness. The insect-mound code belongs to Lithodytes lineatus. These are changes in conditional expectations, not nest counts.
* All 29 Rhombophryne species have their dominant range in the 0–60° E, 30° S–0° bin. Only .00154 of .06056 falls within occupied cells. Blocks at 120–180° E, 10° S–10° N contribute .04578 together. The comparison links uncertain foam codes from Madagascar to other microhylids in the same family and repertoire strata. The geographic pattern should not be described as a local Madagascar deficit.
* Branch 6992 includes 19 Leptodactylus, six Adenomera and one Lithodytes. Its nested branch 7054 matches the 19 Leptodactylus species. Branch 8153 contains only nine matched Rhombophryne. Thirty builders have no exact tree match, including 20 of the 29 Rhombophryne species. The complete taxonomic and tree-only analyses therefore differ.

## Robustness

After withholding the 29 uncertain Rhombophryne and two Japanese Rhacophorus, D is .04563 and .03886. Removing Leptodactylus then yields −.00991 and −.01965. Removing Engystomops pustulosus and Lithodytes lineatus together instead yields −.00130 and −.01170. The latter pair gives the smallest remaining contrast at both grains among all 21 × 7 removals taking one species from each of the same parent strata. This is a post hoc influence rank. The two species were selected from the deletion results. The insect-mound species is alone in its geographic subgroup within that stratum.

Selected sensitivity comparisons use 199 draws, removing the same number globally for a family, or matching the number per original parent stratum for genera and branches. At 200 km, upper reference tails for loss are .035 for Leptodactylidae, .080 for Microhylidae, .195 for Leptodactylus, .005 for Rhombophryne and .250 for branch 6992. These are exploratory, uncorrected comparisons. Large leverage does not establish that the lineage is unusual for its size and composition.

## Reconstruction

The [script](../../scripts/lineage.py) reconstructs the 983 and 3,071 historical cells from archived grids and builder incidence. It holds cells and block weights fixed, including cells dropping below two builders. The analysis covers the 439 builders with documented external structures. Taxonomic deletions cover 19 families and 57 genera. The consensus tree gives 610 distinct nonempty proper descendant sets on 409 matched builders, including 409 terminal and 201 internal sets. Identical descendant sets are collapsed. Branch numbers are traversal IDs in this tree only. Broad near-root deletions such as 406 of 409 tips are retained in the table but remove almost the entire sample.

Within each family × log range size bin × built count × total count stratum, recalculate dominant-region subgroup sizes after each deletion. For subgroup size n and h local members, the count for j retained local members after shuffling is C(h,j) C(n−h,h−j) after cancellation of the subgroup allocation denominator. Convolve across subgroups and divide by C(N,m) for m local members in the parent of size N. Conditional on j retained, compute category absence by sampling j local and m−j nonlocal donors without replacement. Multiply absence probabilities across strata. This integrates over all size-matched random partitions. Small cases are checked by enumeration. The actual geographic means reproduce 2.496602078 and 2.472205276. The original 499-draw baseline differs slightly from the integrated reference. No new significance claim is made for the original contrast.

[Deletion estimates](deletions.csv) · [Branch membership](members.csv) · [Block and category contributions for original losses above .003](localization.csv) · [Controls](controls.csv) · [Joint removals](joint.csv) · [147 matched pairs](matched_pairs.csv)

[Verified Actions run](https://github.com/zuizui0223/aeco/actions/runs/50559595957), artifact 17338602041, ZIP SHA256 bc58fe9ed222289f0e4d45bf6bf8f9b00e4e6e6ba03f55bca39880c674433079. All six CSVs agreed with local recomputation. The [workflow](../../.github/workflows/lineage.yml) uses archived inputs that may expire.
