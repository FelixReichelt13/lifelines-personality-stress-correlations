#### =========================================================================
#### 03d_cross_wave_correlations.R
#### -------------------------------------------------------------------------
#### Paper     : Reichelt F. et al. -- Familial Correlation between Personality
####             and Stress Exposure: Insights from the Multigenerational
####             Lifelines Cohort Study. European Journal of Personality
####             (manuscript EJP-26-4766, in revision).
#### Author    : Felix Reichelt  <f.reichelt@umcg.nl>
####
#### What this script does
#### ---------------------
#### Computes the cross-wave **Pearson** and **Spearman** correlations
#### for LTE (12 binary items) and LDI (12 ordinal difficulty items)
#### across the four selected replication waves. These are auxiliary
#### diagnostics; publication Tables S5 and S6 contain questionnaire items.
#### numbers underpin the methodological argument for the latent-factor
#### approach (Methods §2.2, paragraph "We collapsed the four waves
#### into a single latent factor because the sum scores were strongly
#### correlated across waves [LDI Spearman 0.54-0.62] yet ...").
####
#### The script also writes the *factor loadings* of the LTE and LDI
#### one-factor `lavaan` models that produced the latent scores used
#### in scripts 04-05, so the supplement can quote them directly.
####
#### Inputs    : data/data_prepared.Rdata (from script 02) -- needed
####             for the cross-wave correlation. The lavaan loadings
####             at the bottom of the script are EMBEDDED (taken from
####             the latest lavaan run) so the supplementary table renders
####             without re-running the model.
####
#### Outputs   : output/tables/aux_lte_ldi_cross_wave_correlations.tsv
####             output/tables/aux_lte_ldi_factor_loadings.tsv
####
#### Related outputs: Tables S5–S6 (cross-wave correlations / loadings).
#### Version history:
#### 2026-07-15  v1.1  Ani-aligned multiple testing (/16 uni, /75 bivar);
####                   per-component 1-df bivariate LRTs; INTERNAL tables
#### 2026-07-15  v1.0  Initial release
#### =========================================================================

## Required libraries -----------------------------------------------------
##
## Correlations use prepared wave sums. Loadings are read from the saved
## lavaan fits; the script does not refit either factor.
    library(data.table)   # for the `[, ..cols]` indexing pattern used in `wave_cor()`

## Step 1 -- Cross-wave correlations (Pearson + Spearman) -------------------
##
## The sum scores per wave (computed in `02a_score_construction.R`)
## are: LTE_Baseline, LTE_Followup_1B, LTE_Followup_1C,
## LTE_Second_Assess, LDI_Baseline, LDI_Followup_1B, LDI_Followup_1C,
## LDI_Second_Assess.
    load(file.path(DATA_DIR, "data_prepared.Rdata"))
    lte_waves <- c("LTE_Baseline", "LTE_Followup_1B", "LTE_Followup_1C", "LTE_Second_Assess")
    ldi_waves <- c("LDI_Baseline", "LDI_Followup_1B", "LDI_Followup_1C", "LDI_Second_Assess")
    
    wave_cor <- function(dt, cols, method) {
        m <- as.matrix(dt[, ..cols])
      cor(m, use = "pairwise.complete.obs", method = method)}
    
    cross_wave <- rbind(data.frame(inventory = "LTE", method = "Pearson",
                  wave_a = combn(lte_waves, 2)[1, ], wave_b = combn(lte_waves, 2)[2, ], r = wave_cor(baseline, lte_waves, "pearson")[
                    lower.tri(wave_cor(baseline, lte_waves, "pearson"))]),
      data.frame(inventory = "LTE", method = "Spearman",
                  wave_a = combn(lte_waves, 2)[1, ], wave_b = combn(lte_waves, 2)[2, ], r = wave_cor(baseline, lte_waves, "spearman")[
                    lower.tri(wave_cor(baseline, lte_waves, "spearman"))]),
      data.frame(inventory = "LDI", method = "Pearson",
                  wave_a = combn(ldi_waves, 2)[1, ], wave_b = combn(ldi_waves, 2)[2, ], r = wave_cor(baseline, ldi_waves, "pearson")[
                    lower.tri(wave_cor(baseline, ldi_waves, "pearson"))]),
      data.frame(inventory = "LDI", method = "Spearman",
                  wave_a = combn(ldi_waves, 2)[1, ], wave_b = combn(ldi_waves, 2)[2, ], r = wave_cor(baseline, ldi_waves, "spearman")[
                    lower.tri(wave_cor(baseline, ldi_waves, "spearman"))]))
    save_table(cross_wave, "aux_lte_ldi_cross_wave_correlations")

## Step 2 -- Factor loadings from the `lavaan` one-factor models ----------
##
## Current loadings, standard errors and residual variances come from the
## fitted factors saved by 02_data_preparation.R.
    # Export the current fitted factors saved by preparation, without refitting.
    factor_loadings <- do.call(rbind, lapply(c("LTE", "LDI"), function(inv) {
      trait <- c(LTE = "Stressful_life_events", LDI = "Life_difficulties")[[inv]]
      fit <- readRDS(file.path(DATA_DIR, paste0(trait, "_CFA_fit.rds")))
      pe <- lavaan::parameterEstimates(fit)
      loadings <- pe[pe$op == "=~", ]
      residual <- pe[pe$op == "~~" & pe$lhs == pe$rhs, ]
      data.frame(inventory = inv, wave = loadings$rhs, loading = loadings$est, se = loadings$se, residual_var = residual$est[match(loadings$rhs, residual$lhs)])}))
    save_table(factor_loadings, "aux_lte_ldi_factor_loadings")
    message("Step 11 complete. Cross-wave correlations and factor", " loadings written to ", OUT_TABLES)
