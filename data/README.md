# Data folder

Individual-level Lifelines data are not included in the public repository.
Approved access can be requested via https://www.lifelines.nl/researcher.

## Input files

Relatives_with_project_id_M_and_F supplies the pedigree object of the same
name. Its first column is participant ID; the parental columns are FatherID
and MotherID. HouseID_Final_with_project_id supplies the household object;
its first column is ID and fourth column FamID, with HouseID1 available.

The file data_for_baseline.Rdata supplies an object data_for_baseline with
PSEUDOIDEXT, AGE, GENDER and any additional linkage or FDR variables. The
live liability branch needs an FDR flag named fdr_ct, FDR_CT or
fdr_childhoodtrauma. GENDER uses 1 = male and 2 = female. Optional AGE_2B provides follow-up age for CTQ and loneliness descriptives.
The supplied AGE_c_1A, AGE_c_1B, AGE_c_1C and AGE_c_2A columns provide
wave-specific centred ages for the per-wave ACE models in 05b.

The file phenotypes_lifelines.Rdata supplies the scored questionnaire
object phenotypes_lifelines from 02a: ID, Childhoodtrauma, five CTQ subscale
sums, Loneliness, ss_total, Lack_of_social_support and all four LTE/LDI
wave sums. Script 02 attaches these scores to the baseline demographics.
This score file is required by the current preparation script. Run 02a
to build it, or supply the equivalent precomputed phenotypes_lifelines.Rdata.

The file adult_personality_OUTPUT.csv supplies PSEUDOIDEXT, Neuroticism,
Extraversion and Conscientiousness. Each personality domain uses 12 NEO-FFI
items and the 12–60 metric in this replication. The logbook records the
historical instrument note separately.

No separate transformed baseline input is required. Script 05 creates the
INT columns and saves data_int_prepared.rds for the distribution figures.

## Raw questionnaire files for 02a

Place the following files under data/raw:

- CTQ_items.csv: PROJECT_PSEUDO_ID and the 28 CTQ item columns named in 02a.
- Loneliness_items.csv: PROJECT_PSEUDO_ID and the six named loneliness items.
- SocialSupport_items.csv: PROJECT_PSEUDO_ID and spfil_socsup_adu_q_01 through _09.
- Mental_Health_items.csv: PROJECT_PSEUDO_ID, 12 BRUGHA items and 12 GLLM items per selected wave.

The scoring script uses its documented wave suffixes and produces
LTE_Baseline, LTE_Followup_1B, LTE_Followup_1C, LTE_Second_Assess and the
corresponding LDI columns. Map the extraction to these documented names.

## Public item documentation

- CTQ: https://wiki.lifelines.nl/doku.php?id=childhood_trauma_ctq
- Loneliness: https://wiki.lifelines.nl/doku.php?id=loneliness_ls
- SPF-IL: https://wiki.lifelines.nl/doku.php?id=social_functioning_spf-il
- LTE: https://wiki.lifelines.nl/doku.php?id=stress_lte
- LDI: https://wiki.lifelines.nl/doku.php?id=stress_ldi
- NEO: https://wiki.lifelines.nl/doku.php?id=personality_neo
- NEO sums: https://wiki.lifelines.nl/doku.php?id=personality_sum_scores_neo

## Public summary inputs

Script 03b requires `data/sex_summary_verified.tsv` with columns variable,
n_female, mean_female, sd_female, n_male, mean_male and sd_male.
Export these from checked group summaries and identify the scale version.

Script 06b requires `data/ct_subscale_results_verified.tsv`, exported from
the checked CTQ subscale analyses. Retain the estimate, SE or CI, case count,
sample size, cutoff and instrument labels needed to interpret each row.
These are aggregate results rather than participant-level records.
Include the verified files when retaining 03b and 06b in the public release.

## Childhood-trauma liability inputs

Provide the private file `data/ct_relative_inputs_verified.tsv` with columns
`PSEUDOIDEXT`, `Relative_type`, `affected_relative` and `n_relatives_ct_data`.
Each participant has one row for each of the four relative types:
`All first-degree relatives`, `Siblings`, `Parents` and `Offspring`.

`affected_relative` is 1 when an eligible relative has CT and 0 according
to the observed-status definition of the production analysis. Unknown
status remains missing. `n_relatives_ct_data` counts the eligible relatives
with an observed CT phenotype, regardless of whether they are affected.
Exclude self-links. Verify the sibling definition and use the original
CTQ cutoff rule consistently for every relative type. These are private
analysis inputs and must remain outside the public repository.

The published Bos et al. (2025) code is archived at
https://doi.org/10.17605/OSF.IO/7RCVT. Script 06 implements its point and SE
equations with age, sex and the number of phenotyped relatives as covariates.
It writes prevalence Table S13 before reading the relative inputs and
then writes the four-row Table S14.
