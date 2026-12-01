# V3.5 verified rainfall results, 2026-12-01
Run 46615284680, job 142530655163, source 19b8ceb4a0e739e6953256656bad0323033b6ac1; successful. Artifact 15469991479 ZIP SHA256 622c1b67fcb4a34b7c593b5d9b72421c8e970d79b1f54d3eb15e05950002f4ba verified against API. Reaggregated 24 partition/subset comparisons from 12 individual draw tables, checking means, SD, reference tails and sum of category shifts; max discrepancy 1.11e-14. Permutations not independently replayed. Source species_rainfall.csv SHA256 992512548d0224d941907bdb3a8620a1c1b4fc1935ffeb6b3837e7c9fca88b39; summary.json 865047dfbe4525abd201c665f8352b9e020552eac43067d9ddc7cad18154dd29. All 439 builders supported by range-mean GPCP precipitation (2010–2021, native 2.5 degrees).

| contrast | 200 km actual minus size-matched random mean / lower tail | 100 km |
|---|---:|---:|
| budget -> rain | -.034821 / .096 | -.011164 / .350 |
| genus -> rain (primary) | +.015204 / .776 | +.018451 / .738 |
| budget+rain -> geography | -.070586 / .002 | -.063416 / .002 |
| genus+rain -> geography | -.016946 / .124 | -.020240 / .086 |
| geography -> rain | -.003312 / .340 | +.000265 / .418 |
| joint -> rain | +.014351 / .854 | +.014146 / .820 |

Primary rainfall hypothesis unsupported. Geography after family/budget/rain remains supported under specified partition reference; geography after genus+rain not supported. Do not infer non-climatic causality or rainfall mediation. Removing geographic refinement in the six-species Leptodactylus stratum alone changes joint expectation by +.040900/+ .048038, most of the original genus-to-joint deficit. Other three informative strata: Chiromantis (4 species), Rhacophorus (33 and 13). Sparse leverage, same historical data, not independent replication.

## New biological evidence warning
Scherz et al. 2026, DOI 10.3897/vz.76.e172567, p.601, reports major uncertainty about Rhombophryne eggs, larval development and nest type, with a record of R. testudo froglets in a burrow but no direct general confirmation of foam. Current historical table nevertheless has 29 Rhombophryne names with modes 58 or 62. These are source-coded labels, not verified species-specific observed nest placements. The 2026 revision recognizes 27 species after describing seven; historical names/synonyms need audit, not assumed erroneous simply because the counts differ. Miyata et al. 2026 (https://herpetologynotes.org/index.php/hn/article/view/315) also documents fossorial nesting in Zhangixalus arboreus, whose historical portfolio is leaf/branch only. Treat source modes as incomplete, not immutable species attributes. Source PDF extracted text inspected; screenshot requests failed (403/404). No raw publisher workbook independently recovered locally (DNS failure).

Exploratory species-level comparison and source audit follow in V3.6. Do not promote the earlier macroecological signal to a claim about actual verified constructions until evidence quality is audited.
