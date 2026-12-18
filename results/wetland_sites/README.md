# Wetland composition and divergence in nest placement

Across 807 co-ranging congeneric pairs (325 species), a larger seasonal plus ephemeral share did not predict greater placement dissimilarity. The slope per 0.10 increase in share was −0.00081 (upper tail .543 under close-relative swaps). Corresponding upper tails were .185 across 4,248 pairs, .581 within families, .367 in five variable genera and .272 for 113 voucher-supported pairs.

## Separate wetland classes

| Congeneric predictor | Coefficient | Within-genus shuffle | Close-relative swap |
|---|---:|---:|---:|
| Seasonally flooded riverine wetland | +.0175 | .0392 | .4518 |
| Ephemeral wetland | −.0207 | .8806 | .1166 |
| Permanent-water proxy | +.0218 | .0164 | .3354 |

Each coefficient kept its sign after dropping any one genus or geographic block in the adjusted model. The seasonal riverine coefficient changed sign after adding region and species effects. The two positive coefficients resembled their close-relative reference means (.0166 and .0181). The data give little support for additional divergence under that reference. They cannot establish competition or selection.

## Measurement and reproduction

Lehner et al. (2025), [GLWD v2](https://doi.org/10.6084/m9.figshare.28519994), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), [methods](https://doi.org/10.5194/essd-17-2277-2025). We summed 15 arc-second class areas in hectares over shared half-degree range cells. Classes 12–13 represent seasonal riverine flooding, 20–21 ephemeral wetlands and 1, 3, 4 and 6 freshwater lakes, reservoirs, large rivers and other permanent water. The last group is an operational proxy. We repeated the component comparison using class 6 alone. This composite map cannot measure individual ponds, hydroperiod in breeding years or availability at actual nest sites.

Share is (seasonal + ephemeral) / (seasonal + ephemeral + permanent proxy), adjusting for total selected wetland coverage. Component models instead enter three coverage predictors together. All coverage predictors except share are log(1 + 10000 × hectares / gross intersection hectares), including coastal cells without land masking. Shares in the CSV use the full 0–1 scale. All models include rainfall CV, annual precipitation, latitude, phylogenetic distance, shared range size, overlap and taxonomic intercepts. See [baseline](../seasonal_sites/README.md) for region, species and permutation details. All tails test an increase, using 4,999 draws plus observed. Only 16 close-relative swaps change placement. No correction for the exploratory comparisons.

Follow the baseline setup. Extract [run 50269033135](https://github.com/zuizui0223/aeco/actions/runs/50269033135) artifact 17213729379 into water/ (ZIP SHA256 4e67180b505dcae2526cfe1ac3cef80a6dd51d16c7cabade683e06be4efae798). Alternatively run scripts/glwd.py and copy results/glwd/c*.npy into water/. Run OPENBLAS_NUM_THREADS=1 python scripts/wetland_sites.py at repository root. The baseline reruns on import. GitHub Actions prepared GLWD and the statistical analysis ran locally.

[All results](summary.csv) · [Sensitivity to omitted groups](deletions.csv)
