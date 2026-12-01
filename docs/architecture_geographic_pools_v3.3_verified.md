# V3.3 verified results — geography-specific pool structure (2026-12-01 JST)

PR #16, source head 7aa00793f972754fda8e5e6c076200d38aed4538, run 46613203999 job 142523429761 succeeded. Downloaded artifact 15468697684, SHA256 0a30d9d0fc1f545750db0b7c47b398bece87c5c6756c482653986b8ebcddb83c matched API. All archive member SHA256 recorded below. Independently reaggregated both grains and both fixed coverage subsets from cell tables; reconciled parent, actual refined and random-partition mean expectations, and all eight lower reference tails from the 499 individual partition draws at tolerance 1e-10 (tails 1e-12). Individual random partitions and occupancy reconstruction not independently replayed locally; CI enumerated toy selftest and V3.2 MC checks passed.

| grain | observed | exact budget | same-size random geography partition mean | actual geographic expectation | actual vs random interval/tail |
|---|---:|---:|---:|---:|---|
|200 km|2.459634|2.628988|2.612690|2.496602|[2.568758,2.659177], .002|
|100 km|2.431925|2.573639|2.560994|2.472205|[2.515758,2.608221], .002|

Actual geographic refinement reduces original absolute deficit by 78.2% and 71.6%, respectively. Residuals −.036968/−.040281; V3.2 geography-fixed permutation p=.296/.292. The exact expected shift is substantially greater than typical same-size random splitting. Random partitions do NOT match trait-variable species (actual 150 vs mean 235.5/235.3) or phylogeny: this homogeneity is itself descriptive evidence of geographic trait structure, not proof of geography independently causing it. >=50% coverage subset lower reference tails .006/.002. Genus-specific partition mean shifts −.075818/−.047288 relative to same-size random (tails .004/.042), secondary. Geography and genus overlap: neither effect is currently identified independently of the other.

Independent descriptive block audit: actual geography expectation minus cellwise random-partition mean, 200 km block signs negative/positive/zero 17/7/5; 100 km 18/8/1. Dropping each block in turn leaves block-mean differences [−.130795,−.091105] and [−.104841,−.069272]; cell-weighted differences −.109527 and −.089069. Largest negative block differences at 200 km: 10_4 (38 cells, −.8156), 11_4 (one cell, −.7293), 4_3 (116 cells, −.5514). Positive block differences include 5_4 and 6_4. Not a universal regional deficit; do not treat grid cells or scales as independent. No causal, recipient, nest abundance, or engineering-effect claims.

Decision: V3.4 decomposes exact expectation differences by category and family, and tests geographic refinement after genus and the reverse with same-size random splitting. No post-result selection of regions, categories or clades. Same data, follow-up diagnostics.

## Archive member hashes
- exact_grid_100.csv a62a803c2936d4b442efa5551d555492eebe8edc1da183d73a703179d29f4930
- exact_grid_200.csv 6324ba8dd71e183c1764566456fc7f845d17791f331dacc3b49b60e49e02c0aa
- matched_partition_draws_genus_budget_fixed_200.csv b9bb592ea4140d8f9b2cedfce26f4589902fa4d14d2b13cecf3c22ee6aba87af
- matched_partition_draws_genus_budget_fixed_100.csv 52eb8774b55d559f76a11d13830e34b8400d6b3802cb562329dcff9b6bf4b96e
- matched_partition_draws_geography_budget_fixed_100.csv bdb0beaefa935557b0f393712e67e508e564b435e7982503917bf59905d4b082
- matched_partition_draws_geography_budget_fixed_200.csv ac0a45178f891baa386168f67875f01b110f1a1843c756ecf76c688e1a789d38
- summary.json bcb46c70a74857410093d451b9ab5ea381fb33da469a3507535e4ad724f36d62
