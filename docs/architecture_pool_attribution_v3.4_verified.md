# V3.4 verified — geography after genus and category attribution (2026-12-01 JST)

PR #17, run 46613902085, job 142525854464 succeeded on bfb98e642d2eda7ab8af7e7bb6e920e2ed7331be. Artifact 15470705128, ZIP SHA256 e79f3e9c72a9619043349ff9a48e9f0e022f9c25d85ed62d56bd62c905071092 matches API. Local audit reaggregated all 16 contrast/subset combinations across both scales from category, family-category and block tables, and all eight reference tails and means from the 499-draw tables; maximum discrepancy 5.14e-16. CI selftests and cell-level V3.3 reconciliation succeeded. Individual partitions not independently regenerated.

| Scale | genus expectation | joint genus/geography | size-matched random subdivision mean | lower reference tail | coverage50 tail |
|---|---:|---:|---:|---:|---:|
|200 km|2.537088|2.489252|2.529716|.014|.480|
|100 km|2.515926|2.460494|2.506955|.014|.368|

Geography after genus: actual minus random −.040464/−.046461. Four nontrivially split variable parent strata; actual 80 variable species versus random mean 71.06/70.80, so the result is not due simply to fewer variable species. Reverse (genus after geography): −.001460/−.002758, reference tails .370/.330. Coverage >=50% does not independently support the conditional result. Only 8/29 and 9/27 blocks have negative actual genus-to-joint shifts; 7/5 positive, 14/13 zero. Leave-one-block-out exact shift ranges [−.051785,−.019783] and [−.058885,−.025513]. Strongest negative block 2_5 (9/11 cells; −.833333 both). This is a sparse taxonomic/geographic signal rather than a general across-family result.

## Attributions (actual refined minus parent expectation)
| category | 200 km | 100 km |
|---|---:|---:|
| foam_burrow | −.049809 | −.052919 |
| foam_depression | −.007556 | −.008370 |
| foam_constructed_leaf | +.002855 | +.002034 |
| foam_leaf_branch | +.002973 | +.002946 |
| foam_floating | +.003701 | +.000876 |
| remaining eight | 0 | 0 |
| total | −.047836 | −.055433 |

Shapley family attribution: Leptodactylidae −.040900/−.048038 (85.5%/86.7% of net reduction); Rhacophoridae −.006936/−.007395; other 17 families zero. Earlier family-budget to geography contrast has negative contributions from Leptodactylidae, Microhylidae, Limnodynastidae and Hylidae offset by positive Rhacophoridae. Shapley is additive attribution of conditional expectations, not causal contributions or measured nest supply. The result narrows the interpretation to geographically structured foam placement in few lineages. Genus is not a species phylogeny, and climate and evolutionary history remain unseparated. Same incomplete historical data, not independent replication.

Next: explicitly test whether range-scale annual rainfall and precipitation seasonality partition documented builder repertoires, with same-size random reference; then whether geography retains a signal within precipitation strata. Audit all four informative genus-budget strata rather than assuming broad lineage support. No inferred other-species effects.

## Member hashes
- block_100.csv eaffc5161d28ce3824b8e515a1957c4b831b22142c7e0eb2f26b544a9fb66ad8
- block_200.csv b36545eca6fe3fff51ab52c88138846f627456b5f8f725e45dee616f6d75a495
- category_100.csv 633bf6706cff07c83225a0f1056b80319c0f919840a88ab2b0035f6db63dfa00
- category_200.csv 923addc1b3c05df59782879352b2eb58ec7be98efd09d8f7213d5b5240339e6a
- family_category_shapley_100.csv d7d964a38abde2bb8130edde9f2b029408b9d2a0fc69279a5b58856a5d4e5898
- family_category_shapley_200.csv 590671300083b6e4331d473e0af276c2d78170b0ed38af84bedc86281ec4149b
- joint_draws_genus_to_joint_100.csv bd8c18a8e672dc4554aec63c37806c3c8140ae4817c070bf9a23d7c6d9d19063
- joint_draws_genus_to_joint_200.csv e0a3480dcae6e9cdd29a0b96d5de02734f61f9c30d41f9ee64f6aa204c567938
- joint_draws_geography_to_joint_100.csv 12e5f2b584abef843319a886c43bb25ea63de1d259ae4bfbac93b26739c02204
- joint_draws_geography_to_joint_200.csv 4d034666079b77d480e64f9b64339cfba9511bf07bf939be3b65639c3cdc9767
- summary.json 8683820cc049be10f3517b61753f3d52a2bdf7ad823cf37952e9cbbe428e1c78
