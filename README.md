# Familial Correlation between Personality and Stress Exposure
### Insights from the Multigenerational Lifelines Cohort Study

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![R >= 4.2](https://img.shields.io/badge/R-%3E%3D%204.2-blue.svg)](https://www.r-project.org/)
[![ASReml-R](https://img.shields.io/badge/ASReml--R-4.2%2B-success.svg)](https://vsni.co.uk/software/asreml-r/)
[![Status: research code](https://img.shields.io/badge/status-research%20code-orange.svg)]()
[![Open Science](https://img.shields.io/badge/Open%20Science-EJP%2FTOP%20aligned-brightgreen.svg)](OPEN_SCIENCE_STATEMENT.md)

**Authors:** Reichelt, F., Wang, R., Triatin, R. D., Bos, M., Kavousi, M., de Geus, E. J. C., Snieder, H.  
**Journal:** *European Journal of Personality* (manuscript EJP-26-4766, in revision)  
**Institution:** University Medical Center Groningen · [Stress in Action](https://stress-in-action.nl) · [Lifelines](https://www.lifelines.nl)

### About this study

People differ widely in their reports of stressful circumstances. We estimated additive genetic, shared household, and individual specific contributions to self reported stress exposure, personality, and their covariance in the Lifelines Cohort Study.

We used data from more than 140,000 adults in the Lifelines Cohort Study in the Netherlands. The stress measures were childhood trauma, stressful life events, ongoing life difficulties, loneliness, and lack of social support. The personality traits were neuroticism, extraversion, and conscientiousness.

Individuals with higher extraversion and conscientiousness typically reported less stress, especially for loneliness and lack of social support. Individuals with higher neuroticism reported more stress across all domains. With pedigree-based models we estimated genetic, shared household, and person-specific environmental contributions to stress exposure, personality, and their association. Person-specific environmental influences and the shared household environment explained a large part of individual differences in self-reported stress. Self-reported stress exposures were also partly heritable, with the largest genetic influence on retrospectively reported childhood trauma. There was clear overlap in the genetic factors influencing personality and stress exposures. This overlap is consistent with several potential pathways involving environmental exposure, appraisal, recall, and disclosure. The fitted models do not distinguish personality-mediated pathways from other shared influences.

Self-reported stress exposure does not reflect external events alone. Environments, perception, and recall are also linked to personality through overlapping genetic and shared environmental factors.

*Keywords: stress exposure, personality traits, genetic correlation, heritability, stressful life events*

This repository holds the R code for the analyses, tables, and figures in the manuscript.

**Start here:** [`docs/Lifelines_Logbook.Rmd`](docs/Lifelines_Logbook.Rmd)  
**License:** MIT. **Data:** no individual-level Lifelines data included ([details](#data-availability))

Analysis scripts are organised in numbered folders (01_Config through 07_Figures). Open-science documentation is provided in OPEN_SCIENCE_STATEMENT.md. 

## Contents

- [About this study](#about-this-study)
- [Phenotypes](#phenotypes)
- [ACE models with ASReml-R](#ace-models-with-asreml-r)
- [Bivariate pairings](#bivariate-pairings)
- [Transformations and scoring](#transformations-and-scoring)
- [Software](#software)
- [Manuscript output map](#manuscript-output-map)
- [Data availability](#data-availability)
- [Open Science](#open-science)
- [Affiliation](#affiliation)
- [Citation](#citation)

## Phenotypes

Eight phenotypes were analysed using Lifelines pedigree data from adult participants aged 18 years or older. Sample sizes differed across phenotypes and analyses according to measurement availability. The manuscript and supplementary information report the corresponding sample sizes. Further sampling details are in [OPEN_SCIENCE_STATEMENT.md](OPEN_SCIENCE_STATEMENT.md).

| Phenotype | Instrument | Scale in primary analysis |
|-----------|------------|---------------------------|
| `Childhoodtrauma` | CTQ-SF total, 25 clinical items (Bernstein et al., 2003; Thombs et al., 2009) | Continuous (raw) |
| `Loneliness` | Six-item loneliness scale (de Jong Gierveld & van Tilburg, 2006) | Continuous (raw) |
| `Lack_of_social_support` | SPF-IL social well-being, nine items (Nieboer et al., 2005) | Continuous (raw) |
| `Stressful_life_events` | LTE latent factor across waves (Brugha & Cragg, 1990; Rosmalen et al., 2012) | Continuous (fitted factor-score scale) |
| `Life_difficulties` | LDI latent factor across waves (Rosmalen et al., 2012) | Continuous (fitted factor-score scale) |
| `Neuroticism` | NEO-FFI domain score, 12-item metric | Supplied score, range 12–60 |
| `Extraversion` | NEO-FFI domain SUM3, 12-item metric | Supplied score, range 12–60 |
| `Conscientiousness` | NEO-FFI domain SUM3, 12-item metric | Supplied score, range 12–60 |

This public replication uses 12 LDI items per selected wave and a 12-item NEO-FFI metric for each personality domain. The original manuscript instrument description is retained in the logbook. Item-level scoring, exclusions, and the cross-wave latent-factor step for LTE and LDI are documented in [`docs/Lifelines_Logbook.Rmd`](docs/Lifelines_Logbook.Rmd).

The personality framework and Dutch instruments are described by Costa and McCrae (1992) and Hoekstra et al. (2007).

## ACE models with ASReml-R

Univariate and bivariate ACE models were fitted using ASReml-R. The main analyses are implemented in 04_Main_Analysis/04_univariate_heritability.R, 04_Main_Analysis/04b_bivariate_stress_stress.R, and 04_Main_Analysis/04c_bivariate_personality_stress.R. Inverse-normal sensitivity analyses are implemented in 05_Sensitivity/05_sensitivity_int.R. All models adjust for sex, age, and age squared. Additive genetic covariance is modelled using pedigree relatedness, while shared household effects are estimated using household identifiers derived from reported co-residence and postal-code matching among participating relatives. These identifiers may also capture broader residential or contextual similarities. Full model specification and variance-component definitions are in the script headers and the logbook.

Model implementation follows the ASReml-R manual (Butler et al., 2023). The primary multiplicity families follow Ani et al. (2026); boundary variance tests use the stated mixture reference distribution (Self & Liang, 1987).

### Univariate (script 04)

For each phenotype, `04_univariate_heritability.R` fits ACE and its AE and CE submodels. The INT sensitivity uses `05_sensitivity_int.R`. Variance-component tests use the specified boundary correction; the outputs also include information criteria.

| Model | Random terms | Tests via LRT | df (boundary) |
|-------|--------------|---------------|---------------|
| ACE | `vm(ID, Ainv) + idv(HouseID1)` | (reference model) | – |
| AE | `vm(ID, Ainv)` | ACE vs AE → c² = 0 | 1 (0.5·χ²₀ + 0.5·χ²₁) |
| CE | `idv(HouseID1)` | ACE vs CE → h² = 0 | 1 (0.5·χ²₀ + 0.5·χ²₁) |

*e²* is not tested univariately (always present / on the boundary). Bonferroni correction spans 8 phenotypes × 2 tests = **16** (α = .05/16 = .003125).

Wide outputs **S8b** / **S8c** (from script **04**) feed script **04a**, which writes manuscript **Table S9** (long ACE model comparison, one row per nested model). After the inverse-normal sensitivity run (**05**), **04a** reads **S11b** / **S11c** and writes **Table S12** (INT long model comparison). Raw ASReml `varcomp` and fixed effects go to **S8d** / **S8e**.

### Bivariate (scripts 04b and 04c)

Two-trait REML is used for all 25 pairings. Each pair yields phenotypic correlation (*r*<sub>P</sub>: estimate + SE + 95 % CI; **no LRT**), plus *r*<sub>g</sub>, *r*<sub>c</sub>, and *r*<sub>e</sub> each tested with a **separate 1-df LRT** (full model vs sub-model with that cross-trait covariance fixed to zero). Bonferroni correction: 25 pairings × 3 correlations = **75** tests (α = .05/75 ≈ .000667).

Manuscript tables **S15/S18** report estimates and LRT *p* values; **S16/S19** show nested-model comparisons; **S17/S20** show A/C/E decomposition. `*_INTERNAL.tsv` files (Wald *p*, Bonferroni flags) stay in the repository for audit only. See script **04d** (`04d_significance_audit.R`).

## Bivariate pairings

All primary pairings are fitted on the raw scale in `04b_bivariate_stress_stress.R` or `04c_bivariate_personality_stress.R`.
Each pairing contributes three Bonferroni-tested correlations (*r*<sub>g</sub>, *r*<sub>c</sub>, *r*<sub>e</sub>); phenotypic *r*<sub>P</sub> is estimate + 95 % CI only.

**Stress × stress (10 pairs, Table S15 / Figure 2):**

| | |
|---|---|
| `Childhoodtrauma` × `Loneliness` | `Childhoodtrauma` × `Lack_of_social_support` |
| `Childhoodtrauma` × `Stressful_life_events` | `Childhoodtrauma` × `Life_difficulties` |
| `Loneliness` × `Lack_of_social_support` | `Loneliness` × `Stressful_life_events` |
| `Loneliness` × `Life_difficulties` | `Lack_of_social_support` × `Stressful_life_events` |
| `Lack_of_social_support` × `Life_difficulties` | `Stressful_life_events` × `Life_difficulties` |

**Personality × stress (15 pairs, Table S18 / Figure 3):** every combination of `Neuroticism`, `Extraversion`, or `Conscientiousness` with each of the five stress phenotypes above (3 × 5).

## Transformations and scoring

| Transformation | Script | Notes |
|----------------|--------|-------|
| Rank-based inverse normal (all eight traits) | `05_sensitivity_int.R` | Sensitivity only; primary ACE uses raw scale |
| SPF-IL sign flip → `Lack_of_social_support` | `02a_score_construction.R` | Higher = less support |
| LTE / LDI latent factors (FIML) | `02_data_preparation.R` | Cross-wave one-factor SEM; factor scores retained on the fitted scale |
| CT dichotomisation (liability) | `02_data_preparation.R` | Subscale Bernstein thresholds; continuous total used in ACE |
| Personality domain scores | Supplied NEO-FFI input | Imported as supplied; no additional z-transformation in preparation |

Non-standard scoring conventions (CTQ mean imputation when ≤ 2 items missing per subscale; LTE/LDI complete-case per wave; NEO `_SUM3` rescaling) are documented in [`docs/Lifelines_Logbook.Rmd`](docs/Lifelines_Logbook.Rmd) and [OPEN_SCIENCE_STATEMENT.md](OPEN_SCIENCE_STATEMENT.md).

## Software

| Purpose | Package |
|---------|---------|
| Variance components (ACE) | **`asreml-R`** *(commercial)* |
| Latent factors for LTE / LDI | `lavaan` |
| RRR / liability *h²* | `marginaleffects`, `sandwich` |
| Data handling | `data.table`, `dplyr`, `tidyr` |
| Inverse normal transformation | base R (`qnorm`, `rank`) |
| Figures | `ggplot2`, `patchwork`, `scales` |

`asreml-R` is required by 04, 04b, 04c, 05 and 05b; obtain an academic licence from [vsni.co.uk/software/asreml-r](https://vsni.co.uk/software/asreml-r/).

## Manuscript output map

| Manuscript output | Script(s) | Key repo outputs |
|-------------------|-----------|------------------|
| **Table 1** | 3 | `output/tables/table_1_descriptives_overall.tsv` |
| **Figure 1** | 04, 07 | `table_S8_*`; `output/figures/figure_1_univariate_ace.*` |
| **Figure 2** | 04b, 07 | `table_S15_*`, `table_S17_*`; `figure_2_stress_stress.*` |
| **Figure 3** | 04c, 07 | `table_S18_*`, `table_S20_*`; `figure_3_personality_stress.*` |
| **Suppl. Tables S1–S6** | Supplementary document | Measurement waves and questionnaire items; no cross-wave correlation table numbers |
| **Suppl. Table S7** | 03 | `table_S7_descriptives_by_sex.tsv` (all wave/latent rows, median/IQR and ANOVA) |
| **Suppl. Table S8** | 04 | `table_S8_univariate_ace_full.tsv`; S8b–S8e files are supporting exports |
| **Suppl. Table S9** | 04a | `table_S9_univariate_model_comparison_long.tsv` |
| **Suppl. Table S10** | 05b | `table_S10_perwave_lte_ldi_variance.tsv` (eight wave rows and two latent rows) |
| **Suppl. Table S11** | 05 | `table_S11_int_univariate_ace.tsv` |
| **Suppl. Table S12** | 04a after 05 | `table_S12_int_model_comparison_long.tsv` |
| **Suppl. Table S13** | 06 | `table_S13_ct_dichotomization_prevalence.tsv` |
| **Suppl. Table S14** | Original CT liability pipeline | Four relative-type RRR/liability rows; full production comparison still requires the relative-type linkage/count inputs |
| **Suppl. Tables S15–S17** | 04b | Correlations, nested comparisons and signed decomposition |
| **Suppl. Tables S18–S20** | 04c | Correlations, nested comparisons and signed decomposition |
| **Suppl. Figures S1–S21** | 07b | `output/figures/`; full numbering in the script header |
| **Auxiliary outputs** | 03b, 03c, 03d, 06b and audit | Historical summaries, age diagnostics, cross-wave diagnostics and internal checks; no publication S12b |
| **Audit tables** | 04d | `table_audit_*.tsv`, `audit_summary.txt` |
| **Logbook** | n/a | [`docs/Lifelines_Logbook.Rmd`](docs/Lifelines_Logbook.Rmd) |

## Run order

From the repository root, source `01_Config/01_setup.R`, then 02a, 02, 03,
04, 04b, 04c, 05, 04a, 05b and 04d. Run 07 and 07b after their required
outputs exist. Scripts 03b/03c/03d and the CT branch are separate diagnostics
or supplementary tasks. Keep 04 and 04b functions in the same R session
when running 05. Per-wave models use the supplied wave-specific ages.

The childhood-trauma method follows Wray and Gottesman (2012), with prior
code supplied by Martje Bos (Bos et al., 2025). The published code archive
has DOI [10.17605/OSF.IO/7RCVT](https://doi.org/10.17605/OSF.IO/7RCVT).
The replacement uses its variance-adjusted point estimator, prevalence-based
SE and phenotyped-relative-count covariate. Supply the count as
`count_ct_data`. Reproducing all four S14 rows additionally requires the
relative-specific indicators and counts. The current pooled FDR output
remains auxiliary until that production comparison is complete.

## Data availability

Individual-level Lifelines data cannot be shared because of the participant consent. Bona-fide researchers can apply for access to the same extraction via the Lifelines Research Office (<https://www.lifelines.nl/researcher>); data access is then provided within an approved Lifelines research environment using the scripts in this repository. See [`data/README.md`](data/README.md) for the list of files the scripts expect.

## Open Science

The analysis scripts and methodological documentation are publicly available in this repository. Data-access restrictions, preregistration status, and further reporting information are documented in OPEN_SCIENCE_STATEMENT.md. A permanent archived DOI will be added after a validated release is deposited.

## Affiliation

This study uses data from the [Lifelines Cohort Study](https://www.lifelines.nl) (Sijtsma et al., 2022), a multidisciplinary research project on health and health-related behaviours in a large representative sample of the population of the north of the Netherlands.

This work was carried out in the context of the [Stress in Action](https://stress-in-action.nl) consortium (NWO Gravitation programme), which studies daily-life stress and its impact on mental and cardiometabolic health.

## Citation

Reichelt, F., Wang, R., Triatin, R. D., Bos, M., Kavousi, M., de Geus, E. J. C., & Snieder, H. (2026). *Familial correlation between personality and stress exposure: Insights from the multigenerational Lifelines Cohort Study* [Manuscript in revision]. University Medical Center Groningen.

Reichelt, F. (2026). *Lifelines personality and stress correlations* [Computer software]. GitHub. https://github.com/FelixReichelt13/lifelines-personality-stress-correlations

The manuscript and archived software release do not yet have a verified DOI to add here. Update the software citation with the version and Zenodo DOI when the validated release is archived. See [CITATION.cff](CITATION.cff) for machine-readable metadata.

## References

Ani, A., Nolte, I. M., Vaez, A., & Snieder, H. (2026). Contribution of genetic and environmental factors to obesity indices and their overlap. *Diabetes, Obesity and Metabolism, 28*(4), 3344–3354. https://doi.org/10.1111/dom.70530

Bernstein, D. P., Stein, J. A., Newcomb, M. D., Walker, E., Pogge, D., Ahluvalia, T., Stokes, J., Handelsman, L., Medrano, M., Desmond, D., & Zule, W. (2003). Development and validation of a brief screening version of the Childhood Trauma Questionnaire. *Child Abuse & Neglect, 27*(2), 169–190. https://doi.org/10.1016/S0145-2134(02)00541-0

Bos, M., Monden, R., Wray, N. R., Zhou, Y., Kendler, K. S., Rosmalen, J. G. M., van Loo, H. M., & Snieder, H. (2025). Familial coaggregation and shared familiality of functional and internalizing disorders in the Lifelines cohort. *Psychological Medicine, 55*, Article e126. https://doi.org/10.1017/S003329172500100X

Brugha, T. S., & Cragg, D. (1990). The List of Threatening Experiences: The reliability and validity of a brief life events questionnaire. *Acta Psychiatrica Scandinavica, 82*(1), 77–81. https://doi.org/10.1111/j.1600-0447.1990.tb01360.x

Butler, D. G., Cullis, B. R., Gilmour, A. R., Gogel, B. J., & Thompson, R. (2023). *ASReml-R reference manual* (Version 4.2). VSN International. https://asreml.kb.vsni.co.uk/wp-content/uploads/sites/3/ASReml-R-Reference-Manual-4.2.pdf

Costa, P. T., & McCrae, R. R. (1992). The five-factor model of personality and its relevance to personality disorders. *Journal of Personality Disorders, 6*(4), 343–359. https://doi.org/10.1521/pedi.1992.6.4.343

de Jong Gierveld, J., & van Tilburg, T. G. (2006). A 6-item scale for overall, emotional, and social loneliness: Confirmatory tests on survey data. *Research on Aging, 28*(5), 582–598. https://doi.org/10.1177/0164027506289723

Hoekstra, H., Ormel, J., & de Fruyt, F. (2007). *Handleiding NEO-PI-R en NEO-FFI persoonlijkheidsvragenlijsten*. Hogrefe.

Nieboer, A. P., Lindenberg, S., Boomsma, A., & van Bruggen, A. C. (2005). Dimensions of well-being and their measurement: The SPF-IL scale. *Social Indicators Research, 73*(3), 313–353. https://doi.org/10.1007/s11205-004-0988-2

Rosmalen, J. G. M., Bos, E. H., & de Jonge, P. (2012). Validation of the long-term difficulties inventory (LDI) and the list of threatening experiences (LTE) as measures of stress in epidemiological population-based cohort studies. *Psychological Medicine, 42*(12), 2599–2608. https://doi.org/10.1017/S0033291712000608

Self, S. G., & Liang, K.-Y. (1987). Asymptotic properties of maximum likelihood estimators and likelihood ratio tests under nonstandard conditions. *Journal of the American Statistical Association, 82*(398), 605–610. https://doi.org/10.1080/01621459.1987.10478472

Sijtsma, A., Rienks, J., van der Harst, P., Navis, G., Rosmalen, J. G. M., & Dotinga, A. (2022). Cohort profile update: Lifelines, a three-generation cohort study and biobank. *International Journal of Epidemiology, 51*(5), e295–e302. https://doi.org/10.1093/ije/dyab257

Thombs, B. D., Bernstein, D. P., Lobbestael, J., & Arntz, A. (2009). A validation study of the Dutch Childhood Trauma Questionnaire–Short Form: Factor structure, reliability, and known-groups validity. *Child Abuse & Neglect, 33*(8), 518–523. https://doi.org/10.1016/j.chiabu.2009.03.001

Wray, N. R., & Gottesman, I. I. (2012). Using summary data from the Danish National Registers to estimate heritabilities for schizophrenia, bipolar disorder, and major depressive disorder. *Frontiers in Genetics, 3*, Article 118. https://doi.org/10.3389/fgene.2012.00118

**Contact:** Felix Reichelt, University Medical Center Groningen, f.reichelt@umcg.nl
