# V3.2 verified result (2026-12-01 JST)

## Provenance
PR #15, run 46604615668, job 142494114392 completed successfully, source head e0c04f0468855e84d79990372cbe9f5b0c3cf952. Downloaded artifact 15464654306; SHA256 8434fadf57e857a1a86af74faff56791b33ff224eadc70529c357965b06db9f6 matches API digest.
Members: builder_grid_200km.csv 2894d7d0bae4f5ea2d3961f721adf05156507f30c40e41937b3c7fff8a72eab0; builder_grid_100km.csv 39c0a03bc5b87a9e505f8df84703c27af21a9b403afd5493bf602cd40296a51c; summary.json bc67d8682ec28022a1fdadd4f883343974221355177e3bdb1b56b48468926ebb. Independently reaggregated all 72 observed/expected pairs (36 per grain) from the cell CSVs, agreement within 1e-10; duplicate incidence arithmetic exactly verified. Individual permutation samples not independently replayed.

## Results
Fixed 983 cells in 29 blocks at 200 km and 3,071 in 27 blocks at 100 km, each >=2 documented builders and >=5 known traits.
| Grain | Conditional null | Observed richness | Expected | Delta | two-sided p |
|---|---|---:|---:|---:|---:|
|200|builder fixed|2.45963|2.60744|-0.14780|.086|
|200|budget fixed (primary)|2.45963|2.62835|-0.16872|.008|
|200|genus + budget|2.45963|2.53745|-0.07781|.050|
|200|geography + budget|2.45963|2.49740|-0.03777|.296|
|100|builder fixed|2.43192|2.55203|-0.12010|.158|
|100|budget fixed|2.43192|2.57312|-0.14119|.056|
|100|genus + budget|2.43192|2.51671|-0.08479|.072|
|100|geography + budget|2.43192|2.47420|-0.04228|.292|

At fixed built-category incidences, missing union types are arithmetically equivalent to duplicate incidences, not demonstrated functional equivalence. Primary result −6.4% relative to expectation; 100 km same sign −5.5% but not conventionally significant. Coverage >=50% (73/255 cells, 12/14 blocks) budget-fixed deltas −0.44587/−0.31317, p=.002/.008, −13.8%/−10.3%; secondary only. >=3 builder sensitivity −0.15996/−0.11930, p=.010/.120. Effective types (built types only) and shared types per builder pair not significant under primary null in either grain (p=.138/.196 and .130/.250). Do not generalize union-richness result to all aspects of overlap.

Equal-block mean primary delta remains negative on omission of any one block: [−.19638,−.14310] and [−.17079,−.11457]. Block signs negative/positive/tied 17/7/5 and 17/9/1. Geographic conditioning reduces the absolute mean deficit by about 77.6%/70.1%, but also reduces variable builder species from 286 to 150 and supported blocks from 26 to 15 at both grains. Genus conditioning leaves 96 variable builders, 16 supported blocks. These reductions are changes in conditional null expectations, not a causal partition into geographic vs local filters.

## Decision
Primary 200-km categorical redundancy signal supported in this data frame; weaker 100-km sensitivity and geographic dependence are retained. This is not independent validation of V3.1 and not observed nest supply. V3.3 will compare exact expected union richness under actual geography and randomly split same-size strata to ask if geography-specific partitioning shifts the null more than generic restrictions. No selection of cells based on observed effects; explicit separation between mean shifts and null leverage. No recipient inference. Trait coverage remains incomplete.
