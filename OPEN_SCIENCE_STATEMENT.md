# Open Science Statement

This statement describes the study materials, data access, analysis scripts and reporting choices under the eight European Journal of Personality Open Science standards.

## Permanent links

| Item | URL |
|---|---|
| Public repository and documentation | <https://github.com/FelixReichelt13/lifelines-personality-stress-correlations> |
| Archived release | Not yet available; DOI to be added after archiving. |
| Lifelines cohort information and data access | <https://www.lifelines.nl/researcher> |
| Lifelines cohort overview (Sijtsma et al., 2022) | <https://doi.org/10.1093/ije/dyab257> |
| ASReml-R 4.2 | <https://vsni.co.uk/software/asreml-r> |

## 1. Preregistration

The hypotheses and analysis plan were not preregistered. The study involved secondary analysis of existing Lifelines data. The manuscript describes the hypotheses, primary analyses and sensitivity analyses. Inverse-normal transformation and alternative childhood-trauma operationalisation were sensitivity analyses. Additional CTQ-SF subscale summaries are exploratory.

## 2. Sampling

Sample size was determined by the available Lifelines extraction and phenotype availability, without an a priori power calculation. Analyses were restricted to participants aged at least 18 years. Sample sizes vary by phenotype and model and are reported in the manuscript and supplementary information.

| Information reported in the manuscript | Value |
|---|---|
| Baseline demographic records, Table 1 | 152,722 |
| Female participants, Table 1 | 89,336 (58.5%) |
| Mean baseline age, Table 1 | 44.6 years (SD 13.1) |
| Families with at least two participants, Supplementary Methods | 30,914 |
| Participants without another participating relative, Supplementary Methods | 40,496 |

These are manuscript sample descriptions; replication sample sizes are calculated from the authorised input data. Pedigree records for unphenotyped ancestors are retained to construct the relationship matrix. Unknown parental identifiers are coded as missing. LTE and LDI wave scores require complete responses to the selected items; partially observed waves can contribute to the subsequent factor model through full-information maximum likelihood. Univariate models use complete observations for their response and required covariates; bivariate models permit a missing response for one trait as specified in the fitting script.

## 3. Open material

Measurement waves and questionnaire items are described in Supplementary Tables S1–S6. Scoring is implemented in `02_Data_Preparation/02a_score_construction.R` and explained under “Item-level scoring” in `docs/Lifelines_Logbook.Rmd`. The Lifelines Wiki provides questionnaire wording, response options and administration details. The public scripts use explicitly mapped input columns; an authorised extraction must be matched to that schema.

| Measure | Items used in the public replication | Primary citation | Public source |
|---|---|---|---|
| CTQ-SF | 25 clinical items; three minimisation/denial items excluded from the total; wave 2B | Bernstein et al., 2003; Thombs et al., 2009 | <https://wiki.lifelines.nl/doku.php?id=childhood_trauma_ctq> |
| De Jong Gierveld Loneliness Scale | Six items; wave 2B | de Jong Gierveld & van Tilburg, 2006 | <https://wiki.lifelines.nl/doku.php?id=loneliness_ls> |
| SPF-IL social well-being | Nine social well-being items from the 15-item instrument | Nieboer et al., 2005 | <https://wiki.lifelines.nl/doku.php?id=social_functioning_spf-il> |
| LTE | 12 binary events at waves 1A, 1B, 1C and 2A | Brugha & Cragg, 1990; Rosmalen et al., 2012 | <https://wiki.lifelines.nl/doku.php?id=stress_lte> |
| LDI | 12 ordinal difficulty items at each selected wave; complete sum 0–24 | Rosmalen et al., 2012 | <https://wiki.lifelines.nl/doku.php?id=stress_ldi> |
| NEO-FFI personality domains | Neuroticism, extraversion and conscientiousness, each expressed on a 12-item metric, range 12–60 | Costa & McCrae, 1992; Hoekstra et al., 2007 | <https://wiki.lifelines.nl/doku.php?id=personality_neo>; <https://wiki.lifelines.nl/doku.php?id=personality_sum_scores_neo> |

The original manuscript instrument description and the public replication specification are distinguished in the logbook. Replication estimates must be checked against the original analysis before being presented as the manuscript results. The authors report no related submitted or accepted papers using these participants and stress/personality measures that require an overlap disclosure.

## 4. Open data

Individual-level Lifelines data are not openly redistributed because access is governed by participant consent and Lifelines data-access agreements. Researchers can apply through Lifelines at the link above. Access is provided in an approved research environment; available environments and requirements are described by [Lifelines](https://www.lifelines-biobank.com/researchers/what-we-offer/research-environments).

The required input files and variables are described in `data/README.md`. Reproducing the variance-decomposition analyses requires phenotype, pedigree and household information. The childhood-trauma recurrence-risk analysis additionally requires the corresponding relative-linkage and phenotype-availability information. No synthetic individual-level dataset is provided.

## 5. Reproducible script

Scripts are organised in numbered folders from `01_Config` to `07_Figures`. The intended archive is a validated release tagged `v1.0`, deposited on Zenodo after acceptance. An archived DOI is not yet available. Exact R and package versions should accompany that release through its saved session information. ASReml-R requires a licence.

| Reproduction task | Current scripts | Requirements |
|---|---|---|
| Assemble embedded historical summaries | `03_Descriptives/03b_anova_sex_diff.R`; `06_CT_Liability/06b_ct_subscale_heritability.R` | Base R and the shared output helper; these scripts assemble stored values and do not refit models |
| Score questionnaires, prepare factors and compute descriptives | `02_Data_Preparation/02a_score_construction.R`; `02_Data_Preparation/02_data_preparation.R`; scripts in `03_Descriptives` other than the embedded summary | Authorised Lifelines inputs and the stated R packages; preparation uses lavaan |
| Fit ACE models | `04_Main_Analysis/04_univariate_heritability.R`; `04_Main_Analysis/04b_bivariate_stress_stress.R`; `04_Main_Analysis/04c_bivariate_personality_stress.R`; both scripts in `05_Sensitivity` | Authorised Lifelines data and licensed ASReml-R |
| Format model comparisons and audit results | `04_Main_Analysis/04a_model_comparison_long_tables.R`; `04_Main_Analysis/04d_significance_audit.R` | Previously fitted table outputs and the stated R packages; no ASReml refit |
| Generate main figures | `07_Figures/07_figures_main.R` | Fitted S8, S15, S17, S18 and S20 table outputs and plotting packages; no ASReml refit |
| Generate supplementary figures | `07_Figures/07b_figures_supplementary.R` | Prepared participant data, saved INT values and fitted Table S11 output; plotting packages |
| Childhood-trauma prevalence and liability branch | `06_CT_Liability/06_rrr_liability_heritability.R` | Authorised CTQ and relative-linkage inputs; CRAN packages for the current regression branch; relative indicators and phenotyped-relative counts, including count_ct_data; published Bos/Wray equations |

The childhood-trauma liability method follows Wray and Gottesman (2012),
with prior implementation by Martje Bos. The published code is archived at
[10.17605/OSF.IO/7RCVT](https://doi.org/10.17605/OSF.IO/7RCVT). The replacement
uses the archived point-estimate and prevalence-SE equations, together with
adjustment for the number of relatives with observed phenotype data. The
exact historical helper in the older uploaded driver is a separate version.
Full agreement with production S14 still requires the original CTQ threshold
definition and all four relative-type inputs. Embedded historical summaries
are distinguished from estimates calculated from current data.

## 6. Transformations and non-standard scoring

| Procedure | Implementation | Corresponding analysis or output |
|---|---|---|
| Rank-based inverse-normal transformation | All eight primary traits in `05_Sensitivity/05_sensitivity_int.R`; random tie breaking with the seed set in setup | Raw ACE: S8/S9 and Figure 1; INT ACE: S11/S12 and Figure S20; INT stress distributions: Figure S19 |
| Direction of social support | `Lack_of_social_support = max(ss_total, na.rm = TRUE) - ss_total` in score construction | Raw `ss_total` is retained for descriptive checking and display |
| LTE/LDI aggregation | One factor per instrument across four waves, with FIML in preparation | Single-wave and latent-factor ACE estimates in S10; Figures S1/S2 show the wave and latent distributions |
| Dichotomous childhood trauma | Any clinical subscale at or above the configured inclusive threshold: EA 12, PA 9, SA 7, EN 14, PN 9 | Continuous CTQ-SF total remains the primary ACE phenotype; S13 reports threshold prevalence and Figure S21 displays thresholds |

The factor scores are retained on their fitted lavaan scale. The public preparation script does not additionally standardise them to SD 1. Personality domain scores are imported from the specified release; the public script does not apply an additional z-transformation.

The scoring code allows within-person mean imputation for up to two missing items in each five-item CTQ subscale, 12 missing items in the 25-item CTQ total, three in the six-item loneliness score and four in the nine-item SPF-IL score. These are the implemented missing-response rules and should be assessed against the scoring convention used for the original analysis. LTE/LDI sums require all 12 selected responses within a wave. LDI responses indicate stress severity rather than binary event occurrence.

Supplied NEO mean-imputed domain sums are expressed on the full 12-item metric. The Lifelines Wiki documents a systematically unadministered extraversion item in the historical release; a 12-item score metric should therefore be distinguished from 12 observed responses. The reported correlation between short and full neuroticism instruments does not establish a correlation between SUM1 and SUM3 scoring variants.

The supplement describes CTQ thresholds using both “at or above” and strict greater-than symbols. The public code uses the inclusive rule above. The original production definition and its agreement with the published counts require confirmation. Parallel analyses using every alternative scoring and missing-response convention are not reported.

## 7. Covariates

The primary variance-decomposition models include sex, centred age and its square:

```r
# Univariate fixed effects
PHENO ~ GENDER + AGE_c + AGE_c2

# Bivariate fixed effects
cbind(P1, P2) ~ trait + trait:GENDER + trait:AGE_c + trait:AGE_c2
```

These covariates account for demographic differences in trait means before estimating the residual genetic and environmental components. The quadratic term permits non-linear age associations. Per-wave LTE/LDI models use the supplied wave-specific ages; the main models use the age variable defined in preparation.

Parallel unadjusted ACE analyses are not reported. This limits fulfilment of the EJP standard requesting analyses with and without covariates; the covariate rationale and the reporting limitation are disclosed here.

## 8. Effects

Descriptive statistics, variance proportions, correlations and their standard errors are reported in the manuscript and supplement. Confidence intervals are included where available. Tables S9 and S12 contain the univariate nested-model comparisons; S16 and S19 contain bivariate comparisons. Exact exported p-values should be retained, with values below .001 optionally presented as p < .001.

| Primary family | Tests | Threshold |
|---|---|---|
| Univariate ACE | Eight phenotypes × two variance components = 16 | .05/16 = .003125 |
| Bivariate ACE | 25 pairs × three cross-trait covariances = 75 | .05/75 ≈ .000667 |

Univariate tests compare ACE with CE for additive genetic variance and ACE with AE for shared-household variance, using the specified 50:50 boundary mixture. Bivariate tests fix one cross-trait covariance at zero at a time and use an ordinary one-degree-of-freedom likelihood-ratio reference distribution. Phenotypic correlation is a derived estimate without a separate likelihood-ratio test. This per-component testing design follows Ani et al. (2026).

The INT univariate comparisons in S12 retain the .05/16 threshold. The audit also reports Benjamini–Hochberg sensitivity results within each covariance type across 25 pairs. Exploratory CTQ subscale summaries are outside the two primary Bonferroni families. Signed A/C/E contributions derive from the same bivariate fits and may be negative.

Wald p-values are retained for internal comparison; the primary bivariate tests use `p_rg`, `p_rc` and `p_re`. Internal consistency is estimated from available stress item data. Personality totals alone do not permit estimation of item-level reliability; published manual estimates are background information rather than reliability calculated in this sample.

## Reporting summary

| Standard | Reporting status |
|---|---|
| Preregistration | Not preregistered; disclosed |
| Sampling | Determination, eligibility and varying sample sizes described |
| Open material | Public questionnaire sources, scoring documentation and code linked |
| Open data | Restricted individual-level data; access route and reason explained |
| Reproducible script | Public scripts; published Bos/Wray method linked; all four childhood-trauma relative-type inputs and production agreement remain to be verified; archive pending |
| Transformations and scoring | Implemented rules and raw/INT comparisons described; all alternative scoring analyses are not reported |
| Covariates | Rationale provided; unadjusted comparisons are not reported |
| Effects | Estimates, uncertainty and tests described; exact exported p-values support final reporting |

The authors request consideration for the Open Materials badge based on the public documentation and analysis materials. Eligibility is determined by the journal. Individual-level data are restricted, and the study was not preregistered.
