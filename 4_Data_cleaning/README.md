# Data cleaning and normalization

This repository contains the code used to perform quality control, filtering, imputation, and batch correction of the Full-scan dataset.

The workflow is divided into three scripts that must be run sequentially:

* `0A_First_steps_data_cleaning.R`
* `0B_App_SERRF.R`
* `0C_Last_part_data_cleaning.R`

The workflow starts from the full-scan feature table generated during the XCMS preprocessing step and produces the final processed feature tables used for downstream statistical analyses.

Input files:

* Full-scan feature table
* Sample metadata

Intermediate files generated during the workflow:

* `myEnvironment7_imputation2E5.RData`
* `positions_na`
* `normalized_by_SERRF.csv`

## External function dependency

The preprocessing workflows require the file `customFunctions.R`, originally developed by Johannes Rainer as part of the xcms-gnps-tools project:

https://github.com/jorainer/xcms-gnps-tools

The version included in this repository was accessed on 2024-11-07 and is reproduced here unchanged in order to ensure long-term reproducibility and traceability of the computational workflow used in this study.

All credit for the development of `customFunctions.R` belongs to Johannes Rainer and contributors to the xcms-gnps-tools project. The file is included solely to facilitate reproducibility of the analyses presented in this repository.

Output files:

* `0_final_feature_table_after_SERRF_RSD20.txt`
* `feature_table_SERRF_RSD20_with_NAs.txt`

Intermediate environments generated during the workflow are stored in the corresponding output folders.
