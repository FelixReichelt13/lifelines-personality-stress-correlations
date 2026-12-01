#### =========================================================================
#### 07b_figures_supplementary.R
#### Reichelt et al. — Lifelines personality and stress replication
####
#### Uses the prepared replication data and fitted Table S11 outputs.
#### S1/S2: four wave distributions plus the latent factor.
#### S3–S16: fourteen individual age panels, using the draft numbering.
#### S17: three personality distributions. S18: five raw stress distributions.
#### S19: five INT stress distributions using the exact values fitted in 05.
#### S20: INT ACE for all eight traits. S21: CTQ subscales and any-trauma status.
####
#### Scores: 12 LDI items; 12-item NEO-FFI domains for N/E/C in this replication.
#### Clinical CTQ subscales contain five items scored 1..5 (sum 5..25).
#### Thresholds are taken from 01_setup.R and use the currently configured
#### inclusive rule. Verify the historical production definition separately.
####
#### Requirements: setup, 02a/02 preparation, 04/04b/04c and 05 completed.
#### Figures are computed from actual data; no approximate histogram counts
#### or illustrative pseudo-samples are used as manuscript observations.
#### =========================================================================

## load libaries
##
    library(data.table)
    library(ggplot2)
    library(patchwork)
    library(scales)
    library(tidyr)
    
    load(file.path(DATA_DIR, "data_prepared.Rdata"))
    int_data <- readRDS(file.path(DATA_DIR, "data_int_prepared.rds"))

## Common labels and exact questionnaire columns -----------------------------
##
    labels <- c(Neuroticism = "Neuroticism", Extraversion = "Extraversion",  Conscientiousness = "Conscientiousness", ss_total = "Social support", Loneliness = "Loneliness", Childhoodtrauma = "Childhood trauma",  
                Stressful_life_events = "Stressful life events (latent)", Life_difficulties = "Life difficulties (latent)",  LTE_Baseline = "Baseline stressful life events", LDI_Baseline = "Baseline life difficulties",
                ea_sum = "Emotional abuse", pa_sum = "Physical abuse", sa_sum = "Sexual abuse",  en_sum = "Emotional neglect", pn_sum = "Physical neglect", CT_dichotomous = "Any childhood trauma")
    lte_cols <- c("LTE_Baseline", "LTE_Followup_1B", "LTE_Followup_1C", "LTE_Second_Assess")
    ldi_cols <- c("LDI_Baseline", "LDI_Followup_1B", "LDI_Followup_1C", "LDI_Second_Assess")

## Supplementary Figures 
##
## S1 and S2: four observed waves and the fitted latent score ------------------
    wave_distribution <- function(cols, latent, title) {keys <- c(cols, latent)
      wave_names <- c("Baseline 1A", "Follow-up 1B", "Follow-up 1C", "Assessment 2A", "Latent factor")
      d <- rbindlist(lapply(seq_along(keys), function(j) {data.table(Wave = wave_names[j], value = baseline[[keys[j]]])}))
      d[, Wave := factor(Wave, levels = wave_names)]
      ggplot(d[!is.na(value)], aes(value)) + geom_histogram(bins = 25, fill = ACE_COLOURS[["h2"]], colour = "white") +
        facet_wrap(~ Wave, scales = "free", ncol = 2) + labs(title = title, x = "Score", y = "Count") + theme_minimal()}
    save_figure(wave_distribution(lte_cols, "Stressful_life_events", "LTE: waves and latent score"), "figure_S1_lte_wave_and_latent_distributions", 10, 10)
    save_figure(wave_distribution(ldi_cols, "Life_difficulties", "LDI: waves and latent score"), "figure_S2_ldi_wave_and_latent_distributions", 10, 10)

## S3–S16: exact age bins, measurement-age mapping and summary type ------------
## Baseline measures use AGE. CTQ and loneliness prefer AGE_2B, where supplied;
## missing follow-up ages fall back to baseline age and should be documented.
    age_2b <- if ("AGE_2B" %in% names(baseline)) baseline$AGE_2B else baseline$AGE
    age_2b <- fcoalesce(age_2b, baseline$AGE)
    age_cols <- c("Neuroticism", "Extraversion", "Conscientiousness", "ss_total", "Loneliness","LTE_Baseline", "LDI_Baseline", "Childhoodtrauma","ea_sum", "pa_sum", "sa_sum", "en_sum", "pn_sum", "CT_dichotomous")
    age_files <- c("neuroticism", "extraversion", "conscientiousness", "social_support", "loneliness","lte_baseline", "ldi_baseline", 
                   "childhood_trauma_total", "emotional_abuse","physical_abuse", "sexual_abuse", "emotional_neglect", "physical_neglect","any_childhood_trauma_prevalence")
    age_for <- setNames(rep(list(baseline$AGE), length(age_cols)), age_cols)
    followup_traits <- c("Loneliness", "Childhoodtrauma", CTQ_SUBSCALE_COLS, "CT_dichotomous")
    age_for[followup_traits] <- rep(list(age_2b), length(followup_traits))
    age_breaks <- c(18, 25, 35, 45, 55, 65, 75, Inf)
    age_labels <- c("18–24", "25–34", "35–44", "45–54", "55–64", "65–74", "75+")
    
    age_summaries <- vector("list", length(age_cols))
    for (j in seq_along(age_cols)) {
      nm <- age_cols[j]
      d <- data.table(value = baseline[[nm]], age = age_for[[nm]])
      d[, age_bracket := cut(age, breaks = age_breaks, labels = age_labels, right = FALSE)]
      s <- d[!is.na(value) & !is.na(age_bracket), .(N = .N, Mean = mean(value), SD = sd(value), Median = median(value), Q1 = unname(quantile(value, .25)), Q3 = unname(quantile(value, .75))), by = age_bracket]
      s[, Phenotype := nm]
      age_summaries[[j]] <- s
  
  ## S10 uses median/Q1/Q3. Other score panels use mean +/- SD.
      median_panel <- nm == "Childhoodtrauma"
      s[, centre := cbind(Mean, Median)[, 1L + as.integer(median_panel)]]
      s[, lower := cbind(Mean - SD, Q1)[, 1L + as.integer(median_panel)]]
      s[, upper := cbind(Mean + SD, Q3)[, 1L + as.integer(median_panel)]]
  ## S16 is prevalence of a binary indicator, not the number of elevated subscales.
      bars <- s[Phenotype != "CT_dichotomous"]
      fig <- ggplot(s, aes(age_bracket, centre, group = 1)) + geom_line(linetype = "dotted") + geom_errorbar(data = bars, aes(ymin = lower, ymax = upper), width = .2) +
        geom_point(colour = ACE_COLOURS[["h2"]], size = 2.5) + geom_text(aes(label = paste0("n = ", N)), y = -Inf, vjust = -0.5, size = 3) + labs(title = labels[[nm]], x = "Age bracket", y = "Score or proportion") +
        theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
        save_figure(fig, paste0("figure_S", j + 2L, "_", age_files[j], "_age"), 8, 6)}
          save_table(rbindlist(age_summaries), "aux_age_bracket_summaries")

## S17/S18: raw distributions and actual panel statistics ----------------------
    raw_cols <- c(PERSONALITY_PHENOTYPES, "Loneliness", "ss_total", "Childhoodtrauma", "Stressful_life_events", "Life_difficulties")
    raw_long <- rbindlist(lapply(raw_cols, function(nm) {data.table(Column = nm, Phenotype = labels[[nm]], value = baseline[[nm]])}))
    raw_long <- raw_long[!is.na(value)]
    distribution_plot <- function(d, title) {stat <- d[, .(label = sprintf("n = %d; mean = %.2f; median = %.2f; range %.2f–%.2f", .N, mean(value), median(value), min(value), max(value))), by = Phenotype]
      ggplot(d, aes(value)) + geom_histogram(bins = 25, fill = ACE_COLOURS[["h2"]], colour = "white") + geom_text(data = stat, aes(x = -Inf, y = Inf, label = label),
                  inherit.aes = FALSE, hjust = -0.02, vjust = 1.1, size = 2.4) + facet_wrap(~ Phenotype, scales = "free", ncol = 2) +labs(title = title, x = "Score", y = "Count") + theme_minimal()}
    save_figure(distribution_plot(raw_long[Column %in% PERSONALITY_PHENOTYPES], "Personality traits: raw distributions"), "figure_S17_distributions_normal", 10, 8)
    save_figure(distribution_plot(raw_long[!Column %in% PERSONALITY_PHENOTYPES], "Stress exposures: raw distributions"), "figure_S18_distributions_skewed", 10, 10)

## S19: the same random-rank INT values used by script 05 -----------------------
## Reverse the lack-of-support INT sign only for the raw-social-support display.
    int_cols <- c(Loneliness = "Loneliness_INT", ss_total = "Lack_of_social_support_INT",Childhoodtrauma = "Childhoodtrauma_INT", Stressful_life_events = "Stressful_life_events_INT",Life_difficulties = "Life_difficulties_INT")
    int_direction <- c(1, -1, 1, 1, 1)
    int_long <- rbindlist(lapply(seq_along(int_cols), function(j) {nm <- names(int_cols)[j]
      data.table(Phenotype = labels[[nm]], value = int_direction[j] * int_data[[int_cols[j]]])}))
    save_figure(distribution_plot(int_long[!is.na(value)], "Stress exposures after INT"),"figure_S19_int_visualization", 10, 10)

## S20: all eight INT ACE estimates from the fitted sensitivity analysis -------
    uni_int <- read.delim(file.path(OUT_TABLES, "table_S11_int_univariate_ace.tsv"))
    uni_int$Phenotype <- sub("_INT$", "", uni_int$Phenotype)
    uni_int$Domain <- c("Stress exposures", "Personality traits")[
      1L + as.integer(uni_int$Phenotype %in% PERSONALITY_PHENOTYPES)]
    uni_long <- pivot_longer(uni_int, c("h2", "c2", "e2"),names_to = "Component", values_to = "Proportion")
    fig_S20 <- ggplot(uni_long, aes(Phenotype, Proportion, fill = Component)) +  geom_col() + geom_text(aes(label = sprintf("%.1f%%", 100 * Proportion)),position = position_stack(vjust = .5), size = 3) +
                 facet_grid(~ Domain, scales = "free_x", space = "free_x") + scale_y_continuous(labels = percent_format()) +  scale_fill_manual(values = ACE_COLOURS) +
                 labs(title = "INT ACE components for all eight phenotypes", x = NULL, y = "Proportion") + theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
                save_figure(fig_S20, "figure_S20_int_ace", 12, 7)

## S21: subscale distributions, configured thresholds and any-trauma status -----
ct_long <- rbindlist(lapply(seq_along(CTQ_SUBSCALE_COLS), function(j) {nm <- CTQ_SUBSCALE_COLS[j]
    data.table(Phenotype = labels[[nm]], value = baseline[[nm]], Threshold = CTQ_MODERATE_THRESHOLDS[j])}))
    ct_long <- ct_long[!is.na(value)]
    cutoffs <- unique(ct_long[, .(Phenotype, Threshold)])
    raw_ct <- ggplot(ct_long, aes(value)) + geom_histogram(binwidth = 1, fill = COR_COLOURS[["rp"]], colour = "white") + geom_vline(data = cutoffs, aes(xintercept = Threshold), linetype = "dotted") +
       facet_wrap(~ Phenotype, nrow = 1, scales = "free_y") + labs(title = "CTQ subscales and configured inclusive thresholds", x = "Subscale sum", y = "Count") + theme_minimal()
    ct_long[, Above := value >= Threshold]
    ct_counts <- ct_long[, .N, by = .(Phenotype, Above)]
    ct_count_plot <- ggplot(ct_counts, aes(Phenotype, N, fill = Above)) + geom_col() + geom_text(aes(label = N), position = position_stack(vjust = .5), size = 3) +
       labs(x = NULL, y = "Count", title = "Below versus at/above the configured threshold") + theme_minimal()
    any_ct <- baseline[!is.na(CT_dichotomous), .N, by = CT_dichotomous]
    any_plot <- ggplot(any_ct, aes(x = "Any childhood trauma", y = N, fill = factor(CT_dichotomous))) + geom_col() + geom_text(aes(label = paste0(N, " (", round(100 * N / sum(N), 1), "%)")),
                             position = position_stack(vjust = .5), size = 3) + labs(x = NULL, y = "Count", fill = "Any trauma", title = "Any-subscale childhood-trauma status") + theme_minimal()
                              save_figure(raw_ct / ct_count_plot / any_plot, "figure_S21_ct_dichotomization_cutoffs", 15, 12)
                              message("Supplementary figures S1–S21 saved to ", OUT_FIGURES)
