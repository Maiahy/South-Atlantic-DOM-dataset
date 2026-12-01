# Data cleaning and normalization

This repository contains the code used to perform quality control, filtering, imputation, and batch correction of the Full-scan dataset.

The workflow is divided into three scripts that must be run sequentially:

* `1_First_steps_data_cleaning.R`
* `2_App_SERRF.R`
* `3_Last_part_data_cleaning.R`

The workflow starts from the full-scan feature table generated during the XCMS preprocessing step and produces the final processed feature tables used for downstream statistical analyses.

Input files:

* Full-scan feature table
* Sample metadata

Intermediate files generated during the workflow:

* `myEnvironment7_imputation2E5.RData`
* `positions_na`
* `normalized_by_SERRF.csv`

Output files:

* `MS1_feature_table_processed_imputed.txt	`
* `MS1_feature_table_processed_withNA.txt`

Intermediate environments generated during the workflow are stored in the corresponding output folders.

## External function dependency

The preprocessing workflows require the file `2_App_SERRF.R`, originally developed by Sili Fan and contributors:

https://github.com/slfan2013/Shiny-SERRF/tree/master

The version included in this repository was accessed on 2025-08-12 and is reproduced here unchanged in order to ensure long-term reproducibility and traceability of the computational workflow used in this study.

All credit for the development of `2_App_SERRF.R` belongs to Sili Fan and contributors. The file is included solely to facilitate reproducibility of the analyses presented in this repository.


## R environment and reproducibility

The R environment is managed using **renv**. The following files are provided to facilitate the restoration of the package environment:

- `renv.lock`: records the R package versions used in the workflow.
- `.Rprofile`: activates the renv environment when the project is opened.
- `.renvignore`: specifies files and directories excluded from dependency discovery.
- `renv/`: contains the files required to activate the renv environment.

To restore the package environment, open the R project and run:

```r
renv::restore()
```

This will install the package versions recorded in `renv.lock` into the local project library.
