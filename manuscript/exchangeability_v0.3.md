# What the geographic comparison controls

The response counts material and placement categories of constructed reproductive structures in an anuran species pool. Species can contribute several categories. Two species with different reproductive modes can share a category, for example by producing floating foam. The analysis cannot establish the diversity of all breeding strategies or the number of nests present.

## Sensitivity to the number of species in variable groups

The original reference matches subgroup sizes within strata. Species in groups with identical repertoires cannot change their assigned repertoire by permutation. We checked whether random subdivisions achieved the same count of species in variable groups as the actual geographic subdivision.

| Voucher frame | Geographic count | Random range | Exact matches / 499 | Full contrast | Low-count contrast (draws) |
|---|---:|---:|---:|---:|---:|
| Primary 200 km | 46 | 49–72 | 0 | −0.0808 | −0.0646 (56) |
| 100 km | 40 | 40–59 | 3 | −0.0949 | −0.0782 (69) |
| Known uncertainty | 26 | 20–43 | 6 | −0.1021 | −0.0885 (55) |
| ≥100 counts | 34 | 34–43 | 6 | −0.1233 | −0.0959 (82) |

The contrast subtracts the mean random expectation from the geographic expectation in categories per cell. For the exploratory low-count comparison we retained the 50 lowest counts plus all ties at the cutoff. In the primary frame these draws had 49–55 variable species. Four of 56 random expectations were at or below the geographic expectation. The smaller contrast is descriptive. The subset was selected after inspecting support and cannot supply a matched test.

## Suggested manuscript qualification

Geographic subdivisions yielded lower expected category richness than size-matched random subdivisions. However, they also placed more species in groups with identical repertoires. In the primary voucher analysis none of 499 random subdivisions matched the geographic count of species in variable groups. The direction persisted among low-count subdivisions, but the data do not separate geographic sorting from the resulting restriction on repertoire exchange. Such homogeneity may itself reflect the geographic clustering of related species.

## Reproduction

[Run 46820900846](https://github.com/zuizui0223/aeco/actions/runs/46820900846), artifact 15575242519. Run `python scripts/audit_exchangeability_v0_3.py ARTIFACT.zip > manuscript/exchangeability_v0.3.csv`. The script verifies the ZIP digest and checks all eight published contrasts and directional tails against summary.json. [Full results](exchangeability_v0.3.csv) include the paired range analyses. Empty contrasts indicate zero support. No new permutations were generated.
