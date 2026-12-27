# Shared genetic susceptibility across musculoskeletal and psychiatric disorders

We compared three dimensions of musculoskeletal disease with four psychiatric spectra. The models estimate how much genetic correlation remains after accounting for multisite chronic pain or a broader measure that also includes pain intensity and clinical diagnoses. The two measures share UK Biobank participants.

## Finding an analysis

| Analysis | Starting point |
|---|---|
| Joint models and pain contrasts | [Genomic SEM](genetic_models/native/sem.R) and the accompanying lavaan specifications |
| Regional genetic correlations | [Factor models](genetic_models/native/lava.R) and [diagnostic models](wave2/analyses/polygenic_local/lava_joint48_v1/) |
| Gene, tissue and cortical annotation analyses | [MAGMA](genetic_models/native/magma.R) and [cortical annotations](genetic_models/native/tau.sh) |
| Instrument selection and Mendelian randomization | [PLINK clumping and MR](instruments/REPRODUCTION/). [MRlap](wave2/analyses/mrlap/) accounts for sample overlap. |
| Pain and subsequent depressive symptoms | [CHARLS and HRS](cohorts/). The Chinese cohort measures the number of painful sites and the US cohort measures interference with usual activities. |

The [model specifications](genetic_models/native/sem/) define the factor, diagnostic and pain contrasts. The [source comparisons](wave2/analyses/source_comparisons/) use alternative GWAS for knee osteoarthritis and major depression.

## Inputs and execution

Start with [data sources and software](INPUTS_AND_SOFTWARE.md) and the [input index](INPUT_INDEX.tsv). The scripts use summary statistics, reference panels and intermediate files stored outside this repository. The two cohort analyses require separate registration. No participant data are included.

Run each analysis from its own working directory after setting the input and output paths. Relative paths under `./references` refer to locally installed reference data or libraries. Some scripts assume an existing checkpoint or a time limit. The archive does not include the complete upstream preparation of harmonised statistics, instrument candidates or figure inputs.

For instrument selection, `clump.sh` reads both KEPT and LD_CLUMPED rows from the original MR_IV_MANIFEST.tsv. PLINK selects instruments from this combined pool using a European reference panel, a 10,000 kb window, r² = 0.001 and p1 = p2 = 5 × 10⁻⁸. Variants with missing, ambiguous or monomorphic reference matches were excluded upstream.

## Figures

The [genetic plots](figures/scripts/) and [cohort plot](cohort_figure/CODE/) use the original numbering. Main figures 1–6 correspond to manuscript figures 2–7. The cohort figure S8 became supplementary figure 1 and figures S1–S7 became supplementary figures 2–8. Only panels A and B of the original S6 appear in supplementary figure 7. The manuscript artwork includes later changes to typography and layout.
