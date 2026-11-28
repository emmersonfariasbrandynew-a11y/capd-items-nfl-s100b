# Reproducibility verification (version 1.1.0)

**Date:** 2026-11-28. **Environment:** R 4.6.1 on Windows 11, with boot 1.3-32, digest 0.6.39, ggplot2 4.0.3, and patchwork 1.3.2 (see `sessionInfo.txt`).

**What was run:** the complete pipeline in `code/` (`Rscript EXECUTAR_ANALISE.R`, scripts 00–10) on the restricted anonymized dataset `capd_items_biomarkers_anonymized.csv` (45 participants, 61 variables; SHA-256 `f31b3a754a9417fe683ee2a98cfa973b36ef6120d3b6c6b28e6e49f2b08870e2`). Before running, the runner checked the SHA-256 of every script and of the dataset against `code/MANIFESTO_EXECUCAO.csv`. Seeds, resample numbers, test families, and thresholds were those of the analysis reported in the article. The run started at 10:36 and finished at 12:50 without errors; all bootstrap estimates were computed with status "ok".

**Scripts 00–09 (tables T1–T19):** the 31 aggregated output tables were compared byte by byte with the outputs of the analysis run reported in the article (`results/`):
- 30 of 31 tables were **identical**, including point estimates, bootstrap confidence intervals, bootstrap p values, and adjusted q values;
- table T1 (sample characteristics) differs only in the age rows: the article reports the median age in months, whereas script 02 describes age in bands (<1, 1–5, ≥6 years). All other rows of T1 are identical. The median age in months reported in the article is reproduced in `A10_descriptives.csv`.

**Script 10 (tables A01–A12):** the additional analyses were compared with the outputs of the analysis run reported in the article. All numerical values (correlations, partial correlations, bootstrap confidence intervals and standard errors, leave-one-out ranges, counts, descriptive statistics, and q values) were **identical**. Differences were limited to presentation: English column names, row order in the adjusted analyses (A04–A07), an added column with the unadjusted estimate (A08), and the merging into one table of the descriptive comparisons between analyzed and comatose children (A11). The files in `results/` are the outputs of this verification run.

**Version 1.1.0 dataset:** the restricted dataset of version 1.0.0 was extended with the variables required by script 10 (age in months, KDIGO stage, kidney replacement therapy, type of shock, pneumonia, and sedative and analgesic doses). Participant codes, row order, and all variables of version 1.0.0 were kept unchanged; the scripts 00–09 outputs above confirm this.

**Code version verified:** relative to the analysis run, the deposited scripts differ only in (i) data input and age description adapted to the repository dataset, (ii) removal of code comments and addition of a short English header to each script, and (iii) edited console messages. After the verification run, three lines of console text were removed from `02_descritivas.R`; scripts 00–02 were rerun with the deposited version, and their six output tables were identical to those of the verification run.

**Notes:**
- Bootstrap resampling depends on row order. The anonymized dataset therefore keeps the row order of the analysis dataset, while participant identifiers were replaced by random codes.
- Individual-level outputs (trajectory tables and figures) and checkpoint files are produced locally by the pipeline but are not part of this repository.
