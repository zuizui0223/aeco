# V4.0 verified — observed inventory pooling, insufficient spatial support

PR #24, source d7f15e921aeadbeef5edf96bfca19bdc8b627bc9; run 46644319699, job 142631384678 success. Artifact 15487216041 downloaded; ZIP SHA256 11363b9de9739b78db19a79389ab785b8ba0d648fe9c63c2bf87fda59e52fc72 matched API. Independent local Python reaggregation of all 24 metric/subset summaries from pool and 1,999-draw CSVs verified means, SDs and both tails, max discrepancy 1.96e-14. Individual permutations not independently replayed. summary.json member SHA256 d1414abfb3ca9293bed6aa753c355b7adb8bb6bec5233c4436d4c85ffd6c1f5e.

Actual archive RAR4, source SHA256 b8469f4dd53dc103646dbea4d9dc7f810f92c3fbb241f2bbe5a89bd3d6800f3f; pinned Git blob matched. 15,765 anuran record rows, 15,762 unique site-taxon pairs, 524 taxon keys in 1,155 sites. 291 exact-name trait matches, 122 builder taxa; median site coverage .7333. Author alias sensitivity 312 matched taxa and 124 builders, no conflicting old/accepted portfolios in source crosswalk.

| Case | Pools | Local obs - null | Pooled obs - null | Gain obs - null | Lower tail of gain |
|---|---:|---:|---:|---:|---:|
|200 km exact 3 sites|4|-.010880|-.259130|-.248249|.1295|
|100 km exact 3 sites|2|+.182758|-.104052|-.286810|.1960|
|200 km all refs|4|-.011412|-.262881|-.251469|.0895|
|200 km author alias 3 sites|4|-.014466|-.265383|-.250917|.1205|

All comparisons failed the fixed minimum 10 pools gate. Descriptive only; no evidence for scale interaction. Primary mean local observed 4.166667 vs 4.177547 expected, pooled 6.25 vs 6.509130, gain 2.083333 vs 2.331582 (~10.65% lower). High-coverage pools identical to all pools for this restricted frame.

## Coordinate code mismatch (identified from actual source summary)
Metadata Table 1 (https://mauriciovancine.github.io/pdf/2018-vancine-etal-metadata.pdf, pp.31–32, extracted text checked; screenshot failed 404) defines dm (municipality or mismatch), dms (grid/transect/vegetation-patch), dd (decimal degrees), utm. Actual source counts: gms 623, gm 221, dd 157, NA 124, utm 38. The V4.0 exact accepted set dms/dd/utm accidentally excludes every gms label. Portuguese graus/minutos/segundos is a plausible explanation, but equivalence is not explicitly documented in this metadata and must be treated as an assumption, not certain author-confirmed correction. V4.0.1 will preserve the strict frame, test gms -> dms as a documented source-code interpretation sensitivity, keep gm and NA excluded, and retain all prior analysis/support gates. Do not reinterpret coordinate labels based on significance. No direct recipient or nest observations.
