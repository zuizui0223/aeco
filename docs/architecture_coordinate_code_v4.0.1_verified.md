# V4.0.1 verified — expanded coordinate interpretation does not support slower structural accumulation

PR #25, source e203b451ea8fb194e0450ebff6e5c004b2eeb4a2, run 46649977103 job 142651233604 succeeded. Artifact 15489437564 downloaded; ZIP SHA256 7a8ce03b2c1ac9e6f3e13424ed182744c532189ec1778d88832a6f013015cf61 matches API. summary.json SHA256 96e766c8b1279f66c71fb7a8c3f74a4bda7b4937e4c303eaa3bd0d9eedf3411c. Independently reaggregated all 30 metric/subset summaries (observed, expectation, delta, SD, both tails) from five pool/draw table pairs; maximum discrepancy 3.55e-14. Also checked cell-level expectation averages. Strict replay metrics identical to V4.0 archive. Individual label permutations not independently replayed locally.

Coordinate-code assumption gms -> dms (not author-confirmed) adds 444 biologically/coordinate eligible anuran sites; 114 -> 558. gm/NA excluded. Primary 30 pools, 90 selected sites, 83 references, 10 variable strata, 48 variable builder species, every pool touched by variable labels. Original strict 4 pools remain underpowered.

| Case | Pools | Mean site delta | Pooled delta | Pooling gain delta | Gain lower tail |
|---|---:|---:|---:|---:|---:|
|200 km three sites|30|-.068112|-.092896|-.024785|.3770|
|100 km three sites|36|-.074329|-.141501|-.067172|.1170|
|200 km all distinct refs|30|-.064128|-.113590|-.049462|.2645|
|200 km alias sensitivity|30|-.088305|-.122094|-.033789|.3395|
|200 km three sites coverage50|29|-.078010|-.081437|-.003427|.5025|
|100 km three sites coverage50|33|-.083810|-.159549|-.075740|.1200|

Primary observed gain 1.588889 vs expected 1.613674 (-1.54%). All expanded cases meet minimum support gate; none of the gain contrasts has lower tail <= .05. Do not present small underpowered V4.0 effect as evidence of scale dependence. Some secondary local deficits have nominal p < .05; neither the primary nor sensitivity gain statistic supports slower accumulation. No equivalence test or proof that effects are zero. Same region, heterogeneous inventories, uncertain source coordinate code interpretation.

Next: compare historical range-map and observed inventory occupancy on the same 200 km geographic cells and shared exact-name builder universe using the same whole-portfolio permutation. This directly examines whether occupancy representation matters after aligning extent, labels and null; also test the earlier geographic partition statistic on the matched survey matrices. No inference of detection-corrected absence, direct nest supply, or causal explanation of prior global discrepancy. Stop searching for favorable grain definitions.
