# V3.0 — Macroecological recipient feasibility and provider composition

## Data and frozen gates
- V1.4 original normalized frog reproductive-mode and historical range-cell data; 200-km and 100-km source artifact 15008616157 (SHA-256 recorded in verified summary).
- Focal consumers: the documented foam-nest-associated Caiusa complex in Asia and Gastrops in the Americas. 1950–2021 coordinate-bearing GBIF records. Strict accepted-name/alias resolution; unresolved ambiguity is excluded.
- Within each prespecified regional domain, select observed target cells and hash-selected background cells in occupied 30° × 20° blocks. Query family-level GBIF coverage for all 52 cell-guild rows. Background is sampling coverage, not confirmed consumer absence.
- Gate: at least 5 family observations per cell, 20 case cells, 20 comparison cells and 5 paired blocks per guild before climate-adjusted prediction. No relaxation after outcomes.
- Initial run stopped because the live reproductive-mode workbook did not match its frozen checksum. Rerun used the previously verified normalized CSV artifact and validated its member checksum. No change to trait assignment. 

## Results
At 200 km, 1,135 cells contain at least five trait-known frog species; 922 contain at least one original potentially exposed species. At 100 km, 3,556 eligible cells, 2,831 with potential exposure. Within the same coarse block and exact trait-known richness, exposure fractions vary in 146/198 strata at 200 km and 214/277 at 100 km. The ranges are at least 20 percentage points in 53 and 87 strata, respectively. However, adjacent equal-richness cells mostly have identical exposure counts (55/439 and 153/2,260 pairs differ). These are descriptive shared-range observations, not independent replication.

Host-family-specific strict exposure (no ground/uncertain modes): within the Asian domain, 240/242 host-family-containing cells have strict exposed species; within the American domain, 469/479. Median strict exposure fraction of the known host-family species pool is 0.721 and 0.400, respectively. Conditioning on block and exact known host-family richness, fractions vary in 31/42 and 35/48 strata; at least 20 percentage points in 20 and 24. Strict exposed richness is correlated with host-family richness (r=0.919 and 0.747). Consequently binary exposure presence is poorly discriminating; fractional composition may retain information, but it does not measure actual nest supply.

The six resolvable focal fly taxa yield only 20 eligible records (Asia 2, Americas 18). One additional focal name, Caiusa violacea, is excluded because the alias set maps to distinct GBIF accepted keys. In the frog frame, 4 case cells remain, with 7 target records; 48 background cells selected. All 52 queries succeeded. Family-coverage threshold leaves only 2 case cells and 5 comparison cells, and only 1 paired block (Asia). Neither guild reaches the model gate. Climate and spatial CV were not executed. No estimate of recipient response, and no evidence of a visual effect or positive enrichment. The fact that all four case cells contain strict exposed host-family species is uninformative given the near-ubiquity of those traits in eligible host-family cells.

## Reproducibility
- Successful workflow: https://github.com/zuizui0223/aeco/actions/runs/46573938630
- Results artifact: 15452505530, SHA-256 11c360032ddee28d4e62580c40ee8103e9f9e465a500b8a304676d73199bd876. Reconciled 52 unique cell-guild rows locally against output.
- Numerical receipt: results/foam_recipient_macro_v3.0_verified_summary.json
- Replay: scripts/provider_composition_v3_0.py OLD_GRID_ZIP NEW_RESULTS_ZIP (archive-derived diagnostic; newly consolidated wrapper not run on CI).
- PR #13 remains draft/unmerged. 
- Next: independent museum locality and direct host-use datasets are needed before rerunning recipient models. Do not substitute generic dipteran richness for the documented interacting guild. If widening the ecological system, prespecify the recipient/structure association and its null independently of outcome. For visual mechanisms, exposure mode is only potential accessibility; calibrated appearance and behavioral use remain missing.
