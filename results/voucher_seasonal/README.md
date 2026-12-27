# Voucher and breeding-season community audit

Fixed comparison pool: 408 builders inherited from PR #52; no exclusion or replacement for missing seasonal data. Predictors and targets use the prior 100 and 200 km grids, 30° × 20° held-out blocks, and nested ridge with buffered folds (one neighboring block removed). The coverage-only baseline includes voucher and calendar availability counts; the spatial model additionally includes voucher-pair portfolio composition. The restricted `pairs` scope comprises region-structure rows with at least two local range carriers.

## Reproducibility

Corrected action run: https://github.com/zuizui0223/aeco/actions/runs/52099307537
Artifact: https://github.com/zuizui0223/aeco/actions/runs/52099307537/artifacts/17972296881
Artifact ZIP SHA256: 60255effe8c38d8edb892dbdc377e085b8232926f4945e025fa13a4befbf187a
Archive contains the full predictions and region-support table as well as the summaries archived here. GBIF DOI 10.15468/dl.gv57xr; Forti et al. breeding calendar source DOI 10.5281/zenodo.6811407.

## Findings

2,239,932 archive records; 55,269 qualifying dated voucher records; 18,679 with known reported uncertainty ≤5 km; 5,506 unique species-location-months representing 154 species. A conservative proximity rule requires distance plus both reported coordinate errors ≤10 km, within the same region block. Six pairs across one target block meet the calendar overlap and same-calendar-month voucher condition. No spatially held-out seasonal comparison was eligible; missing calendars are not evidence of non-overlap. Records may be from different years, and block-scale breeding calendars are not proof of observed local simultaneous breeding.

Spatial-pair-only exploratory results, buffered folds: 100 km all rows RMSE 0.060160 → 0.059699; 200 km 0.058926 → 0.059303. On the >=2 range-carrier subset, 100 km RMSE 0.044898 → 0.045516 and mean block Spearman rho 0.222103 → 0.297422 (11 rankable blocks); 200 km RMSE 0.039312 → 0.039700 and rho 0.423877 → 0.468867 (11 rankable blocks). These are point estimates, not evidence of significant improvement or competition. No consistent joint absolute-error and rank improvement. The requested seasonal mechanism remains untested across independent regions; next collect geographically independent positive breeding/calling calendars with documented locality and date. Do not substitute generic observation months for breeding evidence.
