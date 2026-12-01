# V3.6 verified — uncertainty exclusions (2026-12-01 JST)

Run 46618535312 completed successfully, source 9ad41a9be3b9a57e5ea858084b833ccae743ab32. Artifact 15471901767 ZIP SHA256 b82b67b697c0f4cd9a5ce70cd258ecea83155f5164d2fe54d8f981d8a901fd28 matched the API. Independently read all 12 draw CSVs and verified 24 means, 24 SDs and 24 lower reference tails (max discrepancy 4.45e-16). Species contrast reproduced previous local output. Individual partition permutations not replayed locally. Summary SHA256 ceffa6cf7a73a0ce3d58d4fb5de1d0775e2bf643ca40b9fa5966a38c1b178cdf; raw audit 0c458a62cf33802088528b6d0c2b5ae726538c4fe404cd4cb092d124b5a77de0; species contrast 273c4d168d53d25f998c991c2d5410bd82b4ac76af9d5f181093e12f0cbff3a0.

| Grain | exclusion | family-budget actual minus random / lower tail | genus-budget actual minus random / lower tail |
|---|---|---:|---:|
|200|none|-.116230 / .002|-.040309 / .018|
|200|Rhombophryne 29|-.056729 / .010|-.039693 / .010|
|200|29 + Japanese pair|-.046642 / .024|-.029797 / .106|
|100|none|-.088803 / .002|-.046017 / .012|
|100|Rhombophryne 29|-.046867 / .040|-.046430 / .016|
|100|29 + Japanese pair|-.038911 / .086|-.034378 / .100|

Family-budget >=50% coverage after exclusions of 29/31 species: .010/.036 at 200 km, .008/.018 at 100 km. Genus-budget high-coverage diagnostics unsupported. Revised frame 969 vs 983 cells at 200 km, 3042 vs 3071 at 100 km; same block counts (29/27), median coverage about .219/.217. Exclusions are post-hoc, literature-motivated, and do not establish other labels as verified. Geographic mean-shift signal survives the main 29-species sensitivity but weakens substantially (at 200 km about half), and the stricter 31-species sensitivity no longer supports a within-genus effect. The primary 200 km family-budget lower tail is .010. No causal or independent replication claim.

Raw publisher acquisition failed: the historical URL redirected to https://salamandra-journal.org/ and returned 21487 bytes of HTML, not XLSX (BadZipFile). The original normalized CSV checksum matched, but raw workbook reconciliation is UNVERIFIED. The article PDF is indexed at Zenodo record 5205572; its text confirms Supplementary Table S1 and separate Supplementary Document S3 references. The old publisher directory is indexed, but this does not establish live download access. Alternative metadata and supplement retrieval will be attempted on CI. Screenshots of the Zenodo article and de Sa 2014 PDF failed due to size/restricted URL. No direct observation claims based on the historical table alone.

## Next gate
Independent published Leptodactylinae trait compilation: Pereira et al. 2015 DOI 10.1186/s12862-015-0365-6, Dryad 10.5061/dryad.88kj7, Additional file 2 (35 species, source citations). Its placement coding can be crosswalked independently of Nunes 2021; source overlap means agreement is cross-compilation concordance, not independent field replication. de Sa et al. 2014 DOI 10.2994/SAJH-D-13-00022.1 identifies four species groups, making a genus-only null an insufficient phylogenetic proxy. Audit the six influential Leptodactylus species before further macro inference.
