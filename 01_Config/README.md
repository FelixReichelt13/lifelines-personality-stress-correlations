# 01_Config

Paths, packages, and shared utilities. **Run first.**

| Order | Script | Output |
|---|---|---|
| 1 | [`01_setup.R`](01_setup.R) | Paths, packages, phenotype definitions and output folders |
| 2 | [`01_helpers.R`](01_helpers.R) | Shared functions loaded automatically by setup |

Run `01_setup.R` from the repository root before the analysis scripts. ASReml is loaded by the model-fitting scripts.

```r
setwd("/path/to/lifelines-personality-stress-correlations")
source("01_Config/01_setup.R")
```
