# V4.4.1 verified — temporal support remains insufficient (2026-12-09 JST)

PR #32, source 437e942f6940ec61c1838a7c96b2b73d9428907c; successful run 46832897520, artifact 15580439625. ZIP SHA256 33df866b9485d1f9c8980ace9b170fc3bc710decd82122b43256536e2fd7220d independently matches API; summary.json SHA256 dba6ecf00a0c0a13c7d1e092ced28b0254d3495644cb76618dcd3380e722e76f. Local Python reaggregated all 25 metric summaries from five stream/draw table pairs (4999 draws each): maximum discrepancy 1.11e-16 across observed and expected means, deltas, SD and both tails. Individual label draws were not independently regenerated.

## Lima et al. 2019 original S3
| Frame | Eligible streams | Variable builders | Distinct assignments | Observed category Jaccard | Null mean | Lower tail |
|---|---:|---:|---:|---:|---:|---:|
| All stages | 5 | 6 | 15 | .553333 | .561129 | .4656 |
| Prevalence-conditioned | 5 | 5 | 6 | .553333 | .538740 | .6670 |
| Adults | 2 | 5 | 10 | .500000 | .412457 | .9060 |
| Tadpoles | 1 | 3 | 3 | .333333 | .439888 | .6804 |
| Silva foam categories | 2 | 6 | 60 | .166667 | .300727 | .4348 |

All frames fail frozen support gates. Observed builder taxonomic Jaccard .753333 in primary, but lower categorical than taxonomic turnover is not evidence of excess stability (different dimensions, null comparison unsupported). Main temporal question unadjudicated; no positive or confirmatory negative conclusion. Primary 14/32 historical trait-matched taxa, 9 documented builders, median period coverage .3798. Same imperfectly detected inventory, not actual nest persistence.

## Individual BioTIME studies
All four public individual-study files match V4.4 hashes and row counts. 
| ID | Positive taxa | Historical matched | Documented builders | Recorded sample labels |
|---|---:|---:|---:|---:|
|341|64|46|19|334|
|403|16|9|3|62|
|663|33|15|10|325|
|693|65|8|0|161034|

341 has 612 label-date combinations, valid date/coordinate/abundance entries for all 1841 rows; prior plot gate failed because sample_desc is not exactly the documented permanent plot code. Do not treat 334 labels as permanent plots. Official methods https://biotime.st-andrews.ac.uk/selectStudy.php?study=341 reconfirm 42 plots across seven protected areas, Dec-Feb over two seasons, same protocol. Local raw CSV access failed DNS on Dec 9. Next one schema-only diagnostic of whether a documented A_1–G_42 token exists in the actual event labels, with exact match to all 42 plot identities, uniqueness and date/season checks. No fuzzy aliases, no arbitrary grouping by locations, no outcome-driven parsing. If unresolved, stop the temporal branch rather than weaken support. 403, 663 and 693 do not currently support a new independent adequately variable builder test; 663 is the same underlying study as Lima, and NAAMP has zero documented builders in exact current joins.

## Manuscript decision
Retain V3.3/V3.6–3.8 historical range-based and V4.3.2 voucher-record geographic pool findings as conditional occupancy-source triangulation. V4.3.2 point geography lower tail .018/.002/.002/.008 across four prespecified frames. Do not infer geography independently of ancestry (V3.7 targeted lineage adjustment unsupported), rainfall mediation (V3.5 unsupported), local-to-regional accumulation deficit (V4.0.1 unsupported), or temporal maintenance (support insufficient). No direct ecological-engineering function or recipient fertilization. Existing branch stack unmerged; no changes to earlier results.
