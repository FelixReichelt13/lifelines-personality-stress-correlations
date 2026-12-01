# 04_Main_Analysis

Primary pedigree-based ACE models (ASReml-R).

| Order | Script | Output |
|-------|--------|--------|
| 1 | [`04_univariate_heritability.R`](04_univariate_heritability.R) | Figure 1; S8 |
| 2 | [`04a_model_comparison_long_tables.R`](04a_model_comparison_long_tables.R.R) | S9 (long ACE model comparison); S12 after 05 |
| 3 | [`04b_bivariate_stress_stress.R`](04b_bivariate_stress_stress.R) | Figure 2; S15 - S17 |
| 4 | [`04c_bivariate_personality_stress.R`](04c_bivariate_personality_stress.R) | Figure 3; S18 - S20 |
| 5 | [`04d_significance_audit.R`](04d_significance_audit.R) | Independent audit (`table_audit_*`, `audit_summary.txt`) |

Run scripts 04 and 04b before script 05 (Sensitivity). Script 04d only needs the INTERNAL TSVs from 04–04c.
