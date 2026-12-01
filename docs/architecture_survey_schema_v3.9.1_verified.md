# V3.9.1 verified: no independent survey redundancy support (2026-12-01 JST)

PR #23, source b74c8a946c020d65ce4f7fd49709d8c7e3211a88, run 46635661008, job 142601349483: success. Artifact 15479839207 downloaded; ZIP SHA256 210dbfb87a6cd1ecee16e1213b707b29d32d2f0b3f7e320b75fda92e2db2be30 matches API. Reaggregated 999 draws for all three comparisons and both all/high coverage survey means from site CSV; reported means, SDs and tails matched. Individual permutations not independently regenerated. Raw workbook hashes match V3.9.

| Survey test | Sites | Observed mean | Null mean | Delta | Lower tail |
|---|---:|---:|---:|---:|---:|
| Historical architectures, all |27|4.777778|4.760724|+.017054|.718|
| Historical architectures, coverage50|19|5.105263|5.092461|+.012802|.686|
| Silva source-coded foam types|25|2.400000|2.453574|-.053574|.395|

All support gates passed. No independent survey replication of the historical range-grid richness deficit. Primary 133/268 exact-name trait joins, 60 documented builders, 4 variable strata/23 variable builder species, 22/27 sites affected; median site coverage .555556. Two unresolved source taxon labels were correctly retained in denominators (Flectonotus cf. goeldii; Hylodes gr. lateristrigatus), explaining old strict binomial gate. Many missing exact joins are historical taxonomic names; no inferred matches. Secondary foam test: all 268 mode codes parsed, 39 source foam taxa, 27 exact family joins, 4 variable strata/24 variable species. Same region and different grain, extent and trait coverage than global analysis; different results do NOT establish a scale interaction. The survey uses species inventories, not observed structure supply.

Silva 2012 cross-compilation concordance among 133 overlapping taxa: 127 exact, 4 overlapping multistate, 2 different (Scinax rizibilis, Leptodactylus flavopictus); 127 includes nonfoam-empty vs nonfoam-empty pairs, so do not describe as 127 verified foam placements. Zamudio 2016: all 330 placement labels recognized (216 aquatic, 33 terrestrial no nest, 49 terrestrial nest, 32 aquatic nest); 87 exact joins, 82 same broad construction status, 5 disagreements (Bokermannohyla circumdata, B. hylax, Osteopilus vastus, Pleurodema bufoninum, P. thaul). Most-common vs any-documented trait definitions differ; discrepancies are review candidates, not errors proven by comparison.

Member SHA256: summary.json aba27915f41fa58ff1acbae7e8be6bdb67e58f34d43aadd8d8b362050854ef59; survey_site_metrics.csv 4504bc6e2a1e2b26f20b4f66a8a78e787e048244b06fe962a00054519c25ed7c; survey_null_draws.csv 86f0fa0258b9245d93e198cbe64de1a5c7601f02144b66774bd3649eb3c3acda; silva_source_foam_draws.csv b4ba8fa4aa8e8f2f1f09980483fdfe667e8320bcd25f3a20e54b9ef1f0bd8f25; silva_foam_concordance.csv 08be9ffa7b015711c9ede522db53781c0e0fcc495747c061c61e4da82a5a3276; zamudio_construction_concordance.csv 1ed9a68d1b7574dade869021303458677cbb8514bc1f1f98377e04c5cecbbb45.

Decision: no more treating large global cells as local assemblages. Test scale within one larger published inventory frame with fixed site selections and the same species-label permutations at both grains. ATLANTIC AMPHIBIANS (Vancine et al. 2018, Ecology doi:10.1002/ecy.2392), public author repo contains a fixed archive; potential overlap with Silva underlying inventories, not independent of those data. No actual nest counts or recipient evidence.
