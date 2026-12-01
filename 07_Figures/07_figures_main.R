#### =========================================================================
#### 07_figures_main.R
#### -------------------------------------------------------------------------
#### Paper     : Reichelt F. et al. -- Familial Correlation between Personality
####             and Stress Exposure: Insights from the Multigenerational
####             Lifelines Cohort Study. European Journal of Personality
####             (manuscript EJP-26-4766, in revision).
#### Author    : Felix Reichelt  <f.reichelt@umcg.nl>
####
#### What this script does
#### ---------------------
#### Builds the three main-text figures of the paper. The script is
#### based on current fitted outputs. Run the main analysis scripts
#### first, then source this file to draw Figures 1–3 for that run.
####
#### Figure mapping
#### --------------
####   figure_1_univariate_ace          Figure 1
####     stacked ACE bars (h2, c2, e2) per phenotype on the *baseline*
####     scale (5 stress phenotypes + 3 personality traits).
####
####   figure_2_stress_stress           Figure 2
####     5x5 panel grid for the stress phenotypes:
####       - lower triangle  = signed correlations (rp, rg, rc, re) +/- SE
####       - upper triangle  = signed A/C/E percentage contributions to rp
####       - diagonal        = empty
####
####   figure_3_personality_stress      Figure 3
####     5 (stress) x 3 (personality) grid, where each personality trait
####     gets *two* rows: a Correlation row (rp, rg, rc, re +/- SE) on a
####     correlation axis and a Contribution row showing signed A/C/E
####     percentages of rp, including negative contributions.
####
#### Outputs   : output/figures/figure_*.{png,pdf}
####
#### License   : This script does NOT require ASReml-R. CRAN packages
####             only: ggplot2, patchwork, dplyr, tidyr, scales,
####             grid, gtable.
#### Version history:
#### 2026-07-15  v1.1  Ani-aligned multiple testing (/16 uni, /75 bivar);
####                   per-component 1-df bivariate LRTs; INTERNAL tables
#### 2026-07-15  v1.0  Initial release
#### =========================================================================


## Required libraries -----------------------------------------------------
##
## `01_setup.R` already loads ggplot2, patchwork, scales, dplyr, tidyr.
## `grid` + `gtable` are figure-specific (used to add the right-hand
## "Correlation / Contribution" strip column on Figure 3) and are loaded
## here so the script is self-contained when sourced directly.

    library(ggplot2)      # all figure geoms / themes / scales
    library(patchwork)    # `plot_baseline / plot_int` vertical composition + `plot_layout()`
    library(gtable)       # right-hand strip on Figure 3
    library(grid)         # unit(), textGrob() and gpar()
    library(scales)
    library(dplyr)
    library(tidyr)


## -----------------------------------------------------------------------
## -----------------------------------------------------------------------
## 0. Results from the current fitted analysis
##
## Table S8 supplies raw-scale ACE estimates and delta-method SEs from
## vpredict(). Bivariate tables supply correlations and their SEs. Signed
## decomposition proportions come from the same bivariate fits, so the
## figures do not mix bivariate correlations with univariate variances.
## Run 04, 04b and 04c first. Historical manuscript values belong in the
## archived manuscript; these figures reflect the current replication run.

    univariate_baseline <- read.delim(file.path(OUT_TABLES, "table_S8_univariate_ace_full.tsv"))
    univariate_baseline$Domain <- c("Stress exposures", "Personality traits")[1L + as.integer(univariate_baseline$Phenotype %in% PERSONALITY_PHENOTYPES)]
    
    stress_stress <- read.delim(file.path(OUT_TABLES, "table_S15_bivariate_stress_stress.tsv"))
    names(stress_stress)[match(c("Phenotype1", "Phenotype2", "rp_SE", "rg_SE", "rc_SE", "re_SE"), names(stress_stress))] <- c("Exp1", "Exp2", "rp_se", "rg_se", "rc_se", "re_se")
    ss_decomp <- read.delim(file.path(OUT_TABLES, "table_S17_decomp_stress_stress.tsv"))
    names(ss_decomp)[1:2] <- c("Exp1", "Exp2")
    stress_stress <- merge(stress_stress, ss_decomp[, c("Exp1", "Exp2", "prop_A", "prop_C", "prop_E")], by = c("Exp1", "Exp2"), sort = FALSE)
    ## Mirror both directions for the 5 x 5 grid, including the signed shares.
    stress_stress_full <- rbind(stress_stress, setNames(stress_stress[, c("Exp2", "Exp1", setdiff(names(stress_stress), c("Exp1", "Exp2")))], names(stress_stress)))
    
    personality_stress <- read.delim(file.path(OUT_TABLES, "table_S18_bivariate_personality_stress.tsv"))
    names(personality_stress)[match(c("Personality", "rp_SE", "rg_SE", "rc_SE", "re_SE"), names(personality_stress))] <-c("Trait", "rp_se", "rg_se", "rc_se", "re_se")
    ps_decomp <- read.delim(file.path(OUT_TABLES, "table_S20_decomp_personality_stress.tsv"))
    names(ps_decomp)[1] <- "Trait"
    personality_stress <- merge(personality_stress, ps_decomp[, c("Trait", "Stress", "prop_A", "prop_C", "prop_E")], by = c("Trait", "Stress"), sort = FALSE)


## -----------------------------------------------------------------------
## 1. Figure 1 -- Raw-scale univariate ACE (Stress | Personality)
## -----------------------------------------------------------------------
## Layout taken verbatim from NEWest_baseline_int_plus_perso_11_25.R:
##   - one panel for the five Stress exposures, one for the three
##     Personality traits (facet_grid(~ Domain, scales = "free_x"))

##   - bars are stacked bottom-to-top in the order Ve / Vc / h2
##   - in-bar percentage labels.

    pheno_order <- c(
      ## stress
      "Childhoodtrauma", "Life_difficulties", "Stressful_life_events", "Lack_of_social_support", "Loneliness",
      ## personality
      "Neuroticism", "Extraversion", "Conscientiousness")
    domain_order <- c("Stress exposures", "Personality traits")
    stack_order  <- c("e2", "c2", "h2")  # bottom -> top
    
    ace_long <- function(df, label) {d <- pivot_longer(df, c("h2", "c2", "e2"), names_to  = "Variance_Component", values_to = "Contribution")
      d <- as.data.frame(d)
      d$Variance_Component <- factor(d$Variance_Component, levels = stack_order)
      d$Phenotype <- factor(d$Phenotype, levels = pheno_order)
      d$Domain    <- factor(d$Domain,    levels = domain_order)
      d$Scale     <- label
      d}

uni_long_raw <- ace_long(univariate_baseline, "Baseline (raw)")
# The eight-trait INT results are shown separately in Supplementary Figure S20.
    ace_labels <- c("h2" = expression(Genetic~(h^2)), "c2" = expression(Shared~(c^2)), "e2" = expression(Unique~(e^2)))
    
    ace_bar_plot <- function(d, title) {ggplot(d, aes(Phenotype, Contribution, fill = Variance_Component)) + geom_col() + geom_text(aes(label = sprintf("%.1f%%", 100 * Contribution)), 
                  position = position_stack(vjust = 0.5), size = 4, fontface = "bold") + facet_grid(~ Domain, scales = "free_x", space = "free_x") +
                   scale_fill_manual(values = c("h2" = ACE_COLOURS[["h2"]], "c2" = ACE_COLOURS[["c2"]], "e2" = ACE_COLOURS[["e2"]]), labels = ace_labels, name = "Variance components:") +
        scale_y_continuous(labels = percent_format(accuracy = 1)) + labs(x = NULL, y = "Contribution (%)", title = title, caption = "h2 = Va/Vp, c2 = Vc/Vp, e2 = Ve/Vp") +
        theme_minimal(base_size = 13) + theme(plot.title = element_text(hjust = 0.5, face = "bold"), plot.caption = element_text(hjust = 0.5, size = 8.5),axis.text.x = element_text(angle = 50, hjust = 1, size = 10.5),
              strip.text = element_text(face = "bold", size = 12.5), legend.position = "bottom")}

    plot_baseline <- ace_bar_plot(uni_long_raw, "Baseline data")
    fig1 <- plot_baseline  # Figure 1 is the raw-scale result; INT is Figure S20.
    save_figure(fig1, "figure_1_univariate_ace", width = 12, height = 10)

## -----------------------------------------------------------------------
## 2. Figure 2 -- Stress x Stress 5x5
## -----------------------------------------------------------------------
## Lower triangle  : signed correlations rp, rg, rc, re +/- SE.
## Upper triangle  : signed A/C/E percentage contributions to rp.
## These use the same bivariate fits as Tables S15 and S17. Negative
## contributions remain visible rather than being converted to magnitudes.
## Diagonal         : empty.

    estimate_colors <- c("rp" = COR_COLOURS[["rp"]], "rg" = COR_COLOURS[["rg"]], "rc" = COR_COLOURS[["rc"]], "re" = COR_COLOURS[["re"]])
    
    stress_levels <- c("Childhoodtrauma", "Life_difficulties", "Stressful_life_events", "Lack_of_social_support", "Loneliness")
    
    ss <- stress_stress_full
    ss$Row <- factor(ss$Exp1, levels = stress_levels)
    ss$Col <- factor(ss$Exp2, levels = stress_levels)
    
    ace_upper <- ss[as.integer(ss$Row) < as.integer(ss$Col), ]
    ace_upper$A_pct <- 100 * ace_upper$prop_A
    ace_upper$C_pct <- 100 * ace_upper$prop_C
    ace_upper$E_pct <- 100 * ace_upper$prop_E
    ace_upper$rp_lab <- sprintf("rp = %.2f", ace_upper$rp)
    
    ace_upper_long <- pivot_longer(ace_upper[, c("Row", "Col", "A_pct", "C_pct", "E_pct", "rp_lab")], c("A_pct", "C_pct", "E_pct"), names_to = "Estimate_Type", values_to = "Value_pct")
    
    ace_upper_long$Estimate_Type <- recode(ace_upper_long$Estimate_Type, "A_pct" = "rg", "C_pct" = "rc", "E_pct" = "re")
    ace_upper_long$Estimate_Type <- factor(ace_upper_long$Estimate_Type, levels = c("rp", "rg", "rc", "re"))
    ace_upper_long$Value_plot <- ace_upper_long$Value_pct / 100

## Add a dummy rp tick so rp shows on the x-axis of every upper panel.
    ace_upper_full <- rbind(data.frame(unique(ace_upper_long[, c("Row", "Col", "rp_lab")]), Estimate_Type = factor("rp", levels = c("rp", "rg", "rc", "re")), Value_pct = NA_real_, Value_plot = NA_real_), ace_upper_long)
    
    lower_df <- ss[as.integer(ss$Row) > as.integer(ss$Col), ]
    lower_df <- pivot_longer(lower_df[, c("Row", "Col", "rp", "rp_se", "rg", "rg_se", "rc", "rc_se", "re", "re_se")], c("rp", "rg", "rc", "re"), names_to  = "Estimate_Type", values_to = "Value_signed")
    
    lower_df$SE <- with(lower_df, ifelse(Estimate_Type == "rp", rp_se, ifelse(Estimate_Type == "rg", rg_se, ifelse(Estimate_Type == "rc", rc_se, re_se))))
    lower_df$Estimate_Type <- factor(lower_df$Estimate_Type, levels = c("rp", "rg", "rc", "re"))
    lower_df$upper_se <- pmax(lower_df$Value_signed + lower_df$SE, lower_df$Value_signed - lower_df$SE)
    lower_df$Label_text <- sprintf("%.2f", lower_df$Value_signed)
    lower_df$Label_y    <- pmin(1, lower_df$upper_se + 0.10)
    
    grid_all <- expand.grid(
      Row = factor(stress_levels, levels = stress_levels), Col = factor(stress_levels, levels = stress_levels))
    
    fig2 <- ggplot() + geom_blank(data = grid_all, aes(x = factor("rp", levels = c("rp", "rg", "rc", "re")), y = 0)) +
      geom_col(data = ace_upper_full, aes(x = Estimate_Type, y = Value_plot, fill = Estimate_Type), width = 0.85, position = position_dodge(width = 0.85), na.rm = TRUE) +
          geom_text(data = ace_upper_long, aes(x = Estimate_Type, y = Value_plot, label = paste0(round(Value_pct, 1), "%")), vjust = -0.3, size = 2.6, fontface = "bold") +
      geom_text(data = ace_upper[, c("Row", "Col", "rp_lab")], aes(x = 2.5, y = 0.90, label = rp_lab), inherit.aes = FALSE, size = 3.2, fontface = "bold") +
      geom_col(data = lower_df, aes(x = Estimate_Type, y = Value_signed, fill = Estimate_Type), width = 0.85, position = position_dodge(width = 0.85)) +
      geom_errorbar(data = lower_df, aes(x = Estimate_Type, ymin = Value_signed - SE, ymax = Value_signed + SE), width = 0.2, linewidth = 0.4) +
      geom_hline(data = unique(lower_df[, c("Row", "Col")]), aes(yintercept = 0), linetype = "dotted", colour = "red", linewidth = 0.4) +
      geom_text(data = lower_df, aes(x = Estimate_Type, y = Label_y, label = Label_text), size = 2.6, fontface = "bold") +
      facet_grid(Row ~ Col, scales = "fixed", switch = "y", drop = FALSE) + scale_x_discrete(limits = c("rp", "rg", "rc", "re"), drop = FALSE) +
      scale_y_continuous(breaks = scales::breaks_pretty(n = 5), labels = number_format(accuracy = 0.1), name = "Correlation (lower triangle)",
        sec.axis = sec_axis( ~ . * 100, breaks = c(-20, 0, 50, 100), labels = number_format(accuracy = 1),
          name   = "Signed ACE contribution (%) (upper triangle)")) +
      scale_fill_manual(values = estimate_colors,breaks = c("rp", "rg", "rc", "re"), labels = c("Phenotypic (rp)", "Genetic (rg)","Shared env. (rc)", "Unique env. (re)")) +
      labs(title = "Stress x Stress -- correlations (lower) and ACE decomposition (upper)", x = NULL, y = NULL, fill = "Estimate type") +
      theme_minimal() + theme(legend.position  = "top", legend.title = element_text(size = 9, face = "bold"), legend.text = element_text(size = 8),
            axis.text.x      = element_text(size = 7, angle = 45, vjust = 1, hjust = 1), axis.text.y = element_text(size = 7),
            panel.spacing    = unit(0.5, "lines"), panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
            strip.text.x     = element_text(size = 8, face = "bold", margin = margin(t = 6, b = 6)), strip.text.y = element_text(size = 8, face = "bold", margin = margin(l = 6, r = 6)),
            strip.placement  = "outside", strip.clip = "off", panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "grey85", linewidth = 0.3),
            plot.title       = element_text(size = 11, face = "bold", hjust = 0.5), plot.margin = margin(t = 14, r = 18, b = 14, l = 18))
    
    save_figure(fig2, "figure_2_stress_stress", width = 11, height = 10)

## -----------------------------------------------------------------------
## 3. Figure 3 -- Personality x Stress (paired Correlation + Contribution rows)
## -----------------------------------------------------------------------

    trait_levels  <- c("Conscientiousness", "Extraversion", "Neuroticism")
    
    ps <- personality_stress
    ps$Stress <- factor(ps$Stress, levels = stress_levels)
    ps$Trait  <- factor(ps$Trait,  levels = trait_levels)
    
    ## Signed A/C/E shares from the same personality-stress fits (Table S20).
    ps$A_pct <- 100 * ps$prop_A
    ps$C_pct <- 100 * ps$prop_C
    ps$E_pct <- 100 * ps$prop_E
    ps$rp_lab   <- sprintf("rp = %.2f", ps$rp)
    
    ace_df <- pivot_longer(ps[, c("Trait", "Stress", "A_pct", "C_pct", "E_pct", "rp_lab")],
      c("A_pct", "C_pct", "E_pct"), names_to = "Estimate_Type", values_to = "Value_pct")
    
    ace_df$Estimate_Type <- recode(ace_df$Estimate_Type, "A_pct" = "rg", "C_pct" = "rc", "E_pct" = "re")
    ace_df$Estimate_Type <- factor(ace_df$Estimate_Type, levels = c("rp", "rg", "rc", "re"))
    ace_df$RowType <- factor("Contribution", levels = c("Correlation", "Contribution"))
    ace_df$Y <- ace_df$Value_pct
    
    ace_dummy <- unique(ace_df[, c("Trait", "Stress", "RowType", "rp_lab")])
    ace_dummy$Estimate_Type <- factor("rp", levels = c("rp", "rg", "rc", "re"))
    ace_dummy$Value_pct <- NA_real_
    ace_dummy$Y <- NA_real_
    ace_plot <- rbind(ace_df, ace_dummy[, names(ace_df)])
    
    corr_df <- pivot_longer(
      ps[, c("Trait", "Stress", "rp", "rp_se", "rg", "rg_se", "rc", "rc_se", "re", "re_se")],
      c("rp", "rg", "rc", "re"), names_to = "Estimate_Type", values_to = "Value_signed")
    corr_df$SE <- with(corr_df, ifelse(Estimate_Type == "rp", rp_se, ifelse(Estimate_Type == "rg", rg_se, ifelse(Estimate_Type == "rc", rc_se, re_se))))
    corr_df$Estimate_Type <- factor(corr_df$Estimate_Type, levels = c("rp", "rg", "rc", "re"))
    corr_df$RowType <- factor("Correlation", levels = c("Correlation", "Contribution"))
    corr_df$Y <- corr_df$Value_signed
    corr_df$upper_se <- pmax(corr_df$Value_signed + corr_df$SE, corr_df$Value_signed - corr_df$SE)
    corr_df$lower_se <- pmin(corr_df$Value_signed + corr_df$SE, corr_df$Value_signed - corr_df$SE)
    corr_df$Label_text <- sprintf("%.2f", corr_df$Value_signed)
    corr_df$Label_y    <- ifelse(corr_df$Value_signed >= 0, pmin( 1.0, corr_df$upper_se + 0.20), pmax(-1.0, corr_df$lower_se - 0.20))
    
    row_levels <- c("Conscientiousness - Correlation", "Conscientiousness - Contribution", "Extraversion - Correlation", "Extraversion - Contribution", "Neuroticism - Correlation", "Neuroticism - Contribution")
    corr_df$RowFacet <- factor(paste(corr_df$Trait, "-", corr_df$RowType), levels = row_levels)
    ace_plot$RowFacet <- factor(paste(ace_plot$Trait, "-", ace_plot$RowType), levels = row_levels)
    
    mag_rows  <- row_levels[grepl("Contribution$",  row_levels)]
    corr_rows <- row_levels[grepl("Correlation$", row_levels)]
    bounds <- rbind(expand.grid(RowFacet = mag_rows,  Stress = stress_levels, Estimate_Type = c("rp", "rg", "rc", "re"), Y = c(-100, 200), stringsAsFactors = FALSE),
      expand.grid(RowFacet = corr_rows, Stress = stress_levels, Estimate_Type = c("rp", "rg", "rc", "re"), Y = c(-1, 1),  stringsAsFactors = FALSE))
    
    bounds$RowFacet      <- factor(bounds$RowFacet,      levels = row_levels)
    bounds$Stress        <- factor(bounds$Stress,        levels = stress_levels)
    bounds$Estimate_Type <- factor(bounds$Estimate_Type, levels = c("rp", "rg", "rc", "re"))
    
      nf <- function(z) {z <- ifelse(abs(z) < 1e-10, 0, z)
      number_format(accuracy = 1, trim = TRUE)(z)}
    
    p3 <- ggplot() + geom_point(data = bounds, aes(x = Estimate_Type, y = Y), alpha = 0, size = 0.001) +
      geom_col(data = ace_plot, aes(x = Estimate_Type, y = Y, fill = Estimate_Type), width = 0.85,position = position_dodge(width = 0.85), na.rm = TRUE) +
      geom_text(data = ace_plot[!is.na(ace_plot$Y), ], aes(x = Estimate_Type, y = Y, label = paste0(round(Value_pct, 1), "%")), vjust = -0.3, size = 2.3, fontface = "bold") +
      geom_text(data = ace_plot[ace_plot$Estimate_Type == "re", ], aes(x = 2.5, y = 90, label = rp_lab), inherit.aes = FALSE, size = 3.0, fontface = "bold") +
      geom_col(data = corr_df, aes(x = Estimate_Type, y = Y, fill = Estimate_Type), width = 0.85, position = position_dodge(width = 0.85)) +
      geom_errorbar(data = corr_df, aes(x = Estimate_Type, ymin = pmax(-1.0, Y - SE), ymax = pmin( 1.0, Y + SE)), width = 0.2, linewidth = 0.4) +
      geom_hline(data = unique(corr_df[, c("RowFacet", "Stress")]), aes(yintercept = 0), linetype = "dotted", colour = "red", linewidth = 0.4) +
      geom_text(data = corr_df, aes(x = Estimate_Type, y = Label_y, label = Label_text), size = 2.3, fontface = "bold") +
        facet_grid(RowFacet ~ Stress, scales = "free_y", switch = "y", drop = FALSE, labeller = labeller(RowFacet = function(x) sub(" - (Correlation|Contribution)$", "", x), Stress = label_value)) +
      scale_x_discrete(limits = c("rp", "rg", "rc", "re"), drop = FALSE, expand = expansion(mult = c(0.02, 0.18))) +
      scale_y_continuous(breaks = scales::breaks_pretty(n = 4), labels = nf,    expand = expansion(mult = c(0, 0.04)), name = NULL) +
      scale_fill_manual(values = estimate_colors, breaks = c("rp", "rg", "rc", "re"), labels = c("Phenotypic (rp)", "Genetic (rg)", "Shared env. (rc)", "Unique env. (re)")) +
        labs(title = "Personality x Stress -- Correlation row + Contribution row per trait", x = NULL, y = NULL, fill = "Estimate type") +
      theme_minimal() +  theme(legend.position = "top", legend.title = element_text(size = 9, face = "bold"), legend.text = element_text(size = 8), axis.text.x = element_text(size = 7, angle = 45, vjust = 1, hjust = 1),
            axis.text.y = element_text(size = 7), panel.spacing = unit(0.5, "lines"), panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5), 
            strip.text.x = element_text(size = 8, face = "bold", margin = margin(t = 6, b = 6)), strip.text.y.left  = element_text(size = 7, face = "bold", margin = margin(l = 4, r = 4)),
            strip.placement = "outside", strip.clip = "off", panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "grey85", linewidth = 0.3), plot.title = element_text(size = 11, face = "bold", hjust = 0.5),
            plot.margin = margin(t = 14, r = 10, b = 14, l = 18)) + coord_cartesian(clip = "off")

## Add a right-hand strip column labelling "Correlation" / "Contribution (%)"
    gt <- ggplotGrob(p3)
    right_col_width <- unit(9, "mm")
    gt <- gtable_add_cols(gt, widths = right_col_width, pos = ncol(gt))
    
    panel_layout <- gt$layout[grepl("^panel", gt$layout$name), ]
    row_tops     <- sort(unique(panel_layout$t))
    row_bottoms  <- sapply(row_tops, function(ti) max(panel_layout$b[panel_layout$t == ti]))
    
    row_labels <- ifelse(grepl("Correlation$", row_levels), "Correlation", "Contribution (%)")
    for (i in seq_along(row_tops)) {gt <- gtable_add_grob(gt, grobs = textGrob(row_labels[i], x = unit(0.5, "npc"), y = unit(0.5, "npc"), just = c("centre", "centre"), rot = 270, gp = gpar(fontface = "bold", fontsize = 7)),
        t = row_tops[i], b = row_bottoms[i], l = ncol(gt), r = ncol(gt), name = paste0("right-strip-", i), clip = "off")}
    
    ggsave(file.path(OUT_FIGURES, "figure_3_personality_stress.png"), gt, width = 12, height = 11, dpi = 300)
    ggsave(file.path(OUT_FIGURES, "figure_3_personality_stress.pdf"), gt, width = 12, height = 11)
    
    message("Step 08 complete. Figures 1-3 saved to ", OUT_FIGURES)
