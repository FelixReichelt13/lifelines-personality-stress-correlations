#### =========================================================================
#### 02_data_preparation.R
#### -------------------------------------------------------------------------
#### Paper     : Reichelt F. et al. -- Familial Correlation between Personality
####             and Stress Exposure: Insights from the Multigenerational
####             Lifelines Cohort Study. European Journal of Personality
####             (manuscript EJP-26-4766, in revision).
#### Author    : Felix Reichelt  <f.reichelt@umcg.nl>
####
#### Merges pedigree, household and phenotype files; restricts to adults
#### (>= 18 yr); builds the LTE / LDI cross-wave latent factors via a one-
#### factor SEM in `lavaan` with FIML; creates the dichotomous CT variable
#### for liability / RRR analyses (script 04bc) from CTQ-SF **subscale**
#### moderate/severe thresholds (Bernstein et al., 2003) 
####
#### CT coding  : Childhood trauma is present when at least one CTQ-SF subscale
####              meets the literature-based moderate/severe threshold used in
####              the manuscript and Bernstein et al. (2003): emotional abuse
####              >= 12, physical abuse >= 9, sexual abuse >= 7, emotional
####              neglect >= 14 or physical neglect >= 9. A participant is
####              coded 0 only when all five subscales are observed and none
####              meets its threshold.
####
#### Inputs : the five files defined in 01_setup.R.
#### Output : data/data_prepared.Rdata, with three objects:
####            - baseline      : analysis dataset (baseline scale)
####            - baseline_int  : analysis dataset (INT scale, used in 06)
####            - family_data   : pedigree + household join (used in 03-05)
####
#### Personality scoring for this replication:
####   - Neuroticism, Extraversion and Conscientiousness are each
####     12-item NEO-FFI domain scores, with range 12 to 60.
####   - The personality input supplies these scores under the columns
####     Neuroticism, Extraversion and Conscientiousness.
####   - For NEO-FFI SUM3 scores, the domain item count k is 12:
####     SUM3 = round((SUM2 / NVALID) * 12), using the applicable
####     scoring and missingness rules for the input release.
#### See the Lifelines NEO wiki and the scoring documentation for the
#### personality input used in this replication.
####
#### Pitfalls:
####   - Pedigree IDs must be character / factor, never integer
####   - Unknown parents must be coded NA, not 0 or ""
####   - The factor model requires the specified wave columns
####    (FIML handles participant-level missing responses across these waves)
#### Version history:
#### 2026-07-15  v1.2  CT dichotomous via subscale-specific Bernstein thresholds
#### 2026-07-15  v1.1  Ani-aligned multiple testing (/16 uni, /75 bivar);
####                   per-component 1-df bivariate LRTs; INTERNAL tables
#### 2026-07-15  v1.0  Initial release
#### =========================================================================


## Required libraries -----------------------------------------------------
##
## All are loaded centrally by `01_setup.R`. The block below re-loads them
## explicitly so that this script is also self-contained when read on its
## own (calling `library()` on an already-loaded package is a no-op).

library(data.table)   # fast `data.table` syntax (`[i, j, by]`, `set*` helpers)
library(readr)        # `read_csv()` for the personality file
library(lavaan)       # one-factor CFA for LTE / LDI cross-wave latent score
                      # (`sem()`, FIML missing-data handling, `predict()`
                      # to obtain factor scores for the ASReml step)

## Step 1 — Pedigree and household ---------------------------------------
## The pedigree file contains one row per Lifelines participant with the
## participant id (PSEUDOIDEXT) and the ids of the father and mother. The
## household file maps each participant to a HouseID that we use as the
## "shared environment" effect (c) in the ACE model.

load(PEDIGREE_FILE)                                          # adds `Relatives_with_project_id_M_and_F` to the workspace
load(HOUSEHOLD_FILE)                                         # adds `HouseID_Final_with_project_id`

pedigree  <- copy(as.data.table(Relatives_with_project_id_M_and_F))
setnames(pedigree, 1L, "ID")                                  # input schema: first column is participant ID
household <- as.data.table(HouseID_Final_with_project_id)     # one row per participant: ID, HouseID1, FamID, ...

## Rename the first column to "ID" so it lines up with the pedigree, and
## the fourth column to "FamID" so script 04bc can cluster cluster-robust

## standard errors by family.
setnames(household, c(names(household)[1], names(household)[4]), c("ID", "FamID"))

pedigree[, ID := as.character(ID)]
household[, ID := as.character(ID)]
family_data <- merge(pedigree, household, by = "ID", all.x = TRUE)
## Keep every pedigree row, including ancestors without a household record.

## Step 2 — Phenotypes ---------------------------------------------------
##
## `data_for_baseline.Rdata` supplies demographics, adult eligibility,
## pedigree linkage and any extra analysis variables, including FDR flags.
## Scored questionnaires are attached in Step 3b. Personality is imported
## from the separate CSV. INT is computed later in script 05.

  load(DATA_FILE_BASELINE)
  baseline     <- as.data.table(data_for_baseline)
  baseline_int <- copy(baseline)  # a raw copy; not transformed at this stage
  personality  <- as.data.table(read_csv(PERSONALITY_FILE, show_col_types = FALSE))

## Step 3 — Harmonise IDs, merge family data, centre age ----------------
##
## The same routine is applied to both the baseline and the INT dataset
## so that downstream scripts can treat them interchangeably.

    prepare <- function(dt) {
      dt[, PSEUDOIDEXT := as.character(PSEUDOIDEXT)]                 # ASReml requires factor/character IDs (integer IDs are silently treated as covariates)
      out <- merge(dt, family_data,
                   by.x = "PSEUDOIDEXT", by.y = "ID", all.x = TRUE)  # left join keeps every phenotype row even if pedigree is missing
      mean_age <- mean(out$AGE, na.rm = TRUE)
      out[, AGE_c  := AGE - mean_age]     # centred age, used as fixed effect
      out[, AGE_c2 := AGE_c^2]            # quadratic age, also fixed (captures non-linear age trends; Suppl. Table S7d)
      to_factor(out, c("PSEUDOIDEXT", "FatherID", "MotherID", "GENDER", "HouseID1"))  # ASReml needs these as factors 
    }

    baseline     <- prepare(baseline)
    baseline_int <- prepare(baseline_int)
    # Add the model alias after the joins, to avoid duplicate join-key columns.
    family_data[, PSEUDOIDEXT := as.character(ID)]

## Step 3b — Attach questionnaire scores produced by script 02a ------------
##
## The baseline input supplies demographics and linkage variables. When
## item scores are supplied, use them consistently for all questionnaire
## phenotypes, not just the CTQ subscales. This connects 02a to the analysis.
    ph_path <- file.path(DATA_DIR, "phenotypes_lifelines.Rdata")
      load(ph_path)  # provides phenotypes_lifelines, with one row per ID
      phenotypes_lifelines[, ID := as.character(ID)]
      score_cols <- setdiff(names(phenotypes_lifelines), "ID")
      # Replace existing scored columns; setdiff also handles zero overlaps.
      baseline <- baseline[, setdiff(names(baseline), score_cols), with = FALSE]
      baseline <- merge(baseline, phenotypes_lifelines,
                        by.x = "PSEUDOIDEXT", by.y = "ID", all.x = TRUE)
      baseline_int <- copy(baseline)

## Step 4 — Attach personality (Neuroticism, Extraversion, Conscientiousness)
##
personality[, PSEUDOIDEXT := as.character(PSEUDOIDEXT)]
    trait_cols <- PERSONALITY_PHENOTYPES                             # Replace earlier domain totals before joining the selected replication scores.
    baseline <- baseline[, setdiff(names(baseline), trait_cols), with = FALSE]
    baseline_int <- baseline_int[, setdiff(names(baseline_int), trait_cols), with = FALSE]
    baseline     <- merge(baseline, personality[, c("PSEUDOIDEXT", trait_cols), with = FALSE], by = "PSEUDOIDEXT", all.x = TRUE)


## Step 5 — Adult sample (Methods 2.1) ----------------------------------
    baseline     <- baseline[AGE >= 18]
    baseline_int <- baseline_int[AGE >= 18]

## Step 6 — Latent factors for LTE and LDI ------------------------------
##
## Both questionnaires were administered at multiple waves. The
## manuscript uses one congeneric factor per instrument across waves.
## Supplementary Figures S1 and S2 show wave and latent distributions.
## FIML retains participants with partially observed waves. Participants
## missing every indicator receive a missing factor score.
    lte_waves <- c(
      "LTE_Baseline", "LTE_Followup_1B",
      "LTE_Followup_1C", "LTE_Second_Assess")
    ldi_waves <- c(
      "LDI_Baseline", "LDI_Followup_1B",
      "LDI_Followup_1C", "LDI_Second_Assess")
    required_waves <- c(lte_waves, ldi_waves)
    missing_waves <- setdiff(required_waves, names(baseline))
    if (length(missing_waves)) {stop("Required wave columns absent: ",
                 paste(missing_waves, collapse = ", "))}
    extract_factor <- function(dt, indicators, name) {
      ## Required wave columns were checked once above.
      x <- as.data.frame(dt[, ..indicators])
      usable <- rowSums(!is.na(x)) > 0L                              # lavaan reports an error when no usable observations are available.
      model <- paste0("F =~ ", paste(indicators, collapse = " + "))  # `lavaan` one-factor formula: F =~ wave1 + wave2 + ...
      fit <- lavaan::sem(                                            #  FIML keeps participants with at least one wave observed
        model, data = x[usable, , drop = FALSE],
        missing = "fiml", estimator = "ML"      )
      if (!isTRUE(lavaan::lavInspect(fit, "converged"))) {
        stop(name, ": factor model did not converge")}
      scores <- as.numeric(lavaan::lavPredict(fit))  # fitted-scale factor scores; aligned below
      stopifnot(length(scores) == sum(usable))
          dt[[name]] <- rep(NA_real_, nrow(dt))
      dt[[name]][usable] <- scores
      saveRDS(fit, file.path(DATA_DIR, paste0(name, "_CFA_fit.rds")))
        dt}

    baseline <- extract_factor(baseline, lte_waves, "Stressful_life_events")
      baseline <- extract_factor(baseline, ldi_waves, "Life_difficulties")


## Step 7 — Dichotomous childhood trauma (used by script 06) ------------
##
## CT coding: present when at least one subscale meets its moderate/severe
## threshold (Bernstein et al., 2003; see header). Coded 0 only when all
## five subscales are observed and none meets its threshold. This differs
## from the continuous `Childhoodtrauma` total used in primary ACE models
## (04–05). Extra stored subscale summaries are auxiliary; their production
## thresholds must be checked separately. No total-score cutoff is used here.
    baseline[, CT_dichotomous := ct_dichotomous_moderate(baseline)]

## Step 8 — Save the analysis dataset -----------------------------------
# Restore model grouping factors after the questionnaire/personality joins.
    baseline <- to_factor(baseline, c("PSEUDOIDEXT", "FatherID", "MotherID", "GENDER", "HouseID1"))
# Script 05 creates INT columns from this final, fully aligned raw frame.
       baseline_int <- copy(baseline)
    save(baseline, baseline_int, family_data, file = file.path(DATA_DIR, "data_prepared.Rdata"))
    message("Preparation complete. N(baseline) = ", nrow(baseline), " | N(raw copy) = ", nrow(baseline_int))
