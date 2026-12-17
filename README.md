# Meta-analytic dataset and replication code: dynamic capabilities and organizational performance in public-sector studies

This repository holds the data and R code for a systematic review and random-effects meta-analysis of
quantitative studies on the association between dynamic capabilities and organizational performance in
public-sector organizations. All results reported in the associated manuscript can be reproduced from
the files below.

## Contents

| Path | Description |
|---|---|
| `effect_sizes_long.csv` | 20 effect sizes from 14 studies, one row per coefficient (study, year, country, n, coefficient type, construct, capability type, outcome, outcome domain, measurement, sector, language, publication type) |
| `supplementary_data.xlsx` | Search strategy and strings, PRISMA counts, all screened records, full-text assessment, included and excluded studies, stratified, sensitivity, subgroup and meta-regression results, audit and corrections log, legend |
| `analysis.R` | Reproduces stratified estimates, meta-regressions, subgroups, sensitivity analyses, small-study tests and the forest plot |
| `Figure_1_PRISMA_flow.tif`, `Figure_2_Forest_by_coefficient_type.tif`, `Figure_3_Multilevel_framework.tif` | Figure 1 (PRISMA 2020 flow), Figure 2 (forest plot by coefficient type), Figure 3 (multilevel framework) |

## Coefficient types

A = observed Pearson correlation; B = latent correlation (covariance-based SEM); C = construct-score
correlation (PLS); E = standardized structural coefficient. Zero-order family = A, B, C; conditional
family = E. Multiple effects from one sample are averaged on the Fisher z scale. Structural coefficients
are analyzed in their own metric and, for joint models only, converted with Peterson and Brown (2005)
(r = beta + .05).

## How to run

Requirements: R >= 4.3 and the `metafor` package (>= 4.4).

```r
install.packages("metafor")
# from the repository root:
source("analysis.R")
```

Outputs are written to `output/` (created automatically): `results_main.csv`, `results_metareg.csv`,
`results_subgroups.csv`, `effects_study_level.csv` and `Figure_2_Forest_by_coefficient_type.tif`.

Key results reproduced: zero-order correlations r = .58 (95% CI .46-.69, k = 7); construct-score
correlations r = .64 (.48-.76, k = 4); standardized structural coefficients beta = .23 (.14-.32, k = 7);
all 14 studies with converted coefficients r = .45 (.33-.55), prediction interval -.04 to .76;
coefficient family difference in z = 0.37 (.15-.60), p = .003; zero-order estimates exceed the private-sector benchmark (rc = .296) by z = 0.36 (.19-.53), p < .001.

## Licenses

Code: MIT (see `LICENSE`). Data, figures and documentation: CC BY 4.0 (see `LICENSE-DATA.md`).

## Citation

See `CITATION.cff` or the DOI badge (added after the Zenodo release).
