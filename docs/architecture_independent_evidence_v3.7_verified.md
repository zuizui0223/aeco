# V3.7 verified: lineage sensitivity and independent compilation recovery

Run 46619918400, job 142546634137, source 8f8a2b699c04f11e094457fc74c6443e7e6f0bc6: success. Artifact 15471269275 SHA256 4d309e2ff34f92c6e8d3cde6b67b8fc556b5bd896ee5ccb6fce3d8e5d7b4934c independently matches API. All eight means, SDs and lower reference tails reaggregated from four draw CSVs, maximum discrepancy 4.69e-17. No individual permutation replay. Summary SHA256 f3c88a2b66b1cea21cc58b7781bf384701ccbc93910f04a4fe882ce79d4f62ed.

| Grain | frame | geography after genus + targeted species-group conditioning, actual minus same-size random mean | lower reference tail |
|---|---|---:|---:|
|200|original|-.00814424|.102|
|100|original|-.00946361|.074|
|200|withhold 31 uncertain species|+.00223254|.698|
|100|withhold 31 uncertain species|+.00064791|.442|

Coverage50 tails .422/.346 original, .952/.740 withheld. After targeted group split, raw geographic expectation shift -.031759/-.035885 vs -.047836/-.055433 previously. Primary geography-specific effect no longer supported. This is targeted post-hoc lineage sensitivity, not a full phylogenetic model. Retain the family-level conditional historical pattern but do not assert general within-lineage geographic filtering or independent effects of geography or climate.

## Recovery and first cross-compilation audit
Four Springer DOCX files recovered. MOESM4 is the actual trait table (raw SHA256 1d9043bc8060355076ccc78d79e19a6dd5a8eac18dd8cae3f8dd754b42a0f9c5; extracted table JSON 1e1b9a9fe86dcb40058969ca7fd332688397da48cfdb18fce76fcf7ba5c3ecfa), MOESM2 accessions, MOESM3 PCR, MOESM5 ancestral probabilities. Dryad candidate returned 403; Zenodo 5205572 metadata listed only the Nunes article PDF, not original XLSX. The raw Nunes workbook remains unrecovered.

Pereira et al. 2015 (https://doi.org/10.1186/s12862-015-0365-6), Methods and Table 4: codes 0/1/2/3 correspond to modes 11/13/30/32, mapped to floating/depression/burrow/burrow respectively for external structure comparison (not larval-development equivalence). The publisher HTML and PMC article verified the definitions. Table 35 species, 28 coded, seven question marks left unknown. Compare with all unique source names, not just the range-joined subset. Independently downloaded V1.3 artifact 15006670942 SHA256 d16481b0ab78c642277a2e40a2bc6f2dc119cf1b02631753c0bb73046549322d; normalized source CSV checksum matches. One explicit typographic repair, Adenomera sac i -> Adenomera saci, grounded in ASW https://amphibiansoftheworld.amnh.org/Amphibia/Anura/Leptodactylidae/Leptodactylinae/Adenomera/Adenomera-saci and source accession table; no synonym assumptions. Local audit: 15 exact category sets, one compatible multistate (L. labyrinthicus), zero conflicts, 12 coded names absent in the historical normalized compilation, seven unknown. Of the 16 comparable records, 14 appear in the old range join (13 exact, one compatible); Lithodytes unknown in 2015 but present historically. Agreement is cross-compilation concordance, not independent observation. The 12 missing names are candidates, not yet verified additions to the historical occupancy frame.

Next: add only exact-name range-matched new records, retain historical multistate assignments, report all unresolved names and original-vs-expanded results on a common eligible cell frame with uncertainty exclusions. Expansion in a single family cannot validate generality across families.
