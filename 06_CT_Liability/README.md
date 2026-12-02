# 06_CT_Liability

Supplementary **CTQ liability-scale** heritability (RRR → Wray–Gottesman). Not part of the primary ACE models in folder 04 (those use continuous CTQ total).

| Order | Script | Tables |
|-------|--------|--------|
| 1 | [`06_rrr_liability_heritability.R`](06_rrr_liability_heritability.R) | S11–S12 |
| 2 | [`06b_ct_subscale_heritability.R`](06b_ct_subscale_heritability.R) | S12b (no Lifelines data) |

Dichotomous CT uses subscale-specific Bernstein thresholds (see script 02).
Table S14 requires four analyses: all first-degree relatives, siblings, parents and offspring. Script 06 runs all four analyses from the verified relative-input file. Each remaining analysis needs the matching affected-relative flag and count of relatives with CTQ data.

The liability conversion follows Wray and Gottesman (2012) and the published implementation by Bos et al. (2025), https://doi.org/10.17605/OSF.IO/7RCVT. Confirm the production CTQ cutoff rule before comparing the new results with the manuscript. The current supplement contains no Table S12b.
