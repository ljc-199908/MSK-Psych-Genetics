# Data sources and software

The table links the phenotype names used in the scripts to their source studies. Access conditions vary by dataset. Study identifiers and genome builds are listed in [INPUT_INDEX.tsv](INPUT_INDEX.tsv).

| Input | Source | Phenotype or file selection |
|---|---|---|
| MSKai, MSKbm, MSKdg | Gong et al., 10.1038/s41467-026-72164-7 | [Factor summary statistics](https://doi.org/10.5281/zenodo.19012445). |
| F2–F5 | Grotzinger et al., 10.1038/s41586-025-09820-3 | SCZ/BIP, Neurodevelopmental, Internalizing and Substance in order. |
| MCP and Mixed pain | Johnston et al., 10.1371/journal.pgen.1008164 and Toikumo et al., 10.1038/s41593-026-02455-1 | The meta-analysis includes the MCP sample. |
| KNEE_OA and MDD_noUKBB | [FinnGen R13](https://www.finngen.fi/en/access_results) and [PGC](https://figshare.com/articles/dataset/_/27061255) | M13_ARTHROSIS_KNEE and pgc-mdd2025-no23andMe-noUKBB-eur. |
| M17 and ICD_MDD | [Neale round 2 index](https://nealelab.github.io/UKBB_ldsc/h2_summary_M17.html) and [Howard et al.](https://doi.org/10.7488/ds/2350) | Both-sex M17 and hospital-coded depression. The index alone is insufficient for variant-level replay. |
| Expression and cartilage | [GTEx v8](https://gtexportal.org), [Southam low-grade cartilage](https://personal.broadinstitute.org/ryank/Southam_FunGen_eQTL_LowGradeCartilage.FastQTL_perm_nom_info.ForMSK-KP_16Jan2021.zip), GEO GSE255460 | Obtain tissue data, eQTL summaries and the single-cell atlas separately. |
| CHARLS | [CHARLS](https://charls.charlsdata.com/), waves 2 and 3 | Register and accept the data use conditions. The script uses 2013 and 2015 Health_Status_and_Functioning, 2013 Weights, PSU and Demographic_Background, and 2015 Sample_Infor. |
| HRS | [HRS public survey products](https://hrsdata.isr.umich.edu/data-products/public-survey-data) | Registration and data use conditions apply. The study covers 2016–2018. The script opens h16sta, h16da, trk2022v2, Trk22_WeightsV2 and randhrs1992_2022v2_STATA ZIP archives. Follow-up is represented through Tracker and RAND waves 13 and 14. No separate 2018 Core archive is opened by hrs.py. |

See the supplementary tables for the other diagnostic phenotypes. The analyses also require European LD reference files, the LAVA partitions, annotation files, matched controls for scDRS and the survey coding dictionaries. Use the release specified for each analysis. CHARLS and HRS files must stay in the user’s authorised environment.

## Analysis environments

- Genetic modelling used R 4.5.3, GenomicSEM 0.0.5, lavaan 0.6-21 and data.table 1.17.8. Summary tables used Python 3.11 and pandas 2.3.3.
- Regional, instrumental variable and annotation analyses used LAVA 0.1.5, coloc 5.2.3, PLINK 1.9.1, TwoSampleMR 0.6.29, MRlap 0.0.3.3, MAGMA 1.10 and LDSC 3.0.1.
- Cartilage analyses used scDRS 1.0.3 (tag v1.0.3b), NumPy 1.26.4, Scanpy 1.10.4 and anndata 0.11.4.
- The CHARLS models used survey 4.4.2 and haven. The HRS scripts used Python 3.11, pandas, R 4.5.3 and survey 4.5.
- Other dependencies include Bash, awk, gzip, jsonlite, SciPy, h5py and statsmodels.

## Figures

The R scripts use Arial, Cairo, tidyverse, data.table, scales, patchwork, cowplot, svglite, ragg, grid, ggrepel, ggridges, ggdist, distributional, ComplexHeatmap, circlize, magrittr and viridis. The plotting code from Lai and colleagues also uses here, ggvenn and UpSetR. See the accompanying licence for the terms of reuse.
