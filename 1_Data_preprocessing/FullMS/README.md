# Full MS data preprocessing

This folder contains the R workflow used for the preprocessing of the full-scan LC-MS dataset from the South Atlantic DOM metabolomics study.

## Overview

The preprocessing workflow includes the following steps:

1. Import of centroided full-scan mass spectrometry data and associated metadata.
2. Chromatographic peak detection using XCMS.
3. Peak refinement and retention time alignment.
4. Peak grouping and subsequent data processing.
5. Quality control and generation of intermediate and final feature tables.

The workflow is implemented in R and is provided in the following scripts:

- `2_FullMS_datapreprocessing.R`: main preprocessing workflow for the full-scan dataset.
- `2_Peak_picking_quality_metrics.R`: assessment of chromatographic peak quality.

## Input data

The original centroided mass spectrometry files and the metadata file `Metadata.txt` are publicly available through MetaboLights:

https://www.ebi.ac.uk/metabolights/MTBLS14508

The files should be placed in the project directory in their respective folder.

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

## Output

Intermediate files, quality control plots and processed data products are generated in the `2_Output_files` directory.

The resulting full-scan feature table is subsequently used in the correspondence analysis with the DDA dataset. This step is described in the `2_Correspondance_DDA_fullMS` directory.

## External function dependency

The preprocessing workflows require the file `customFunctions.R`, originally developed by Johannes Rainer as part of the xcms-gnps-tools project:

https://github.com/jorainer/xcms-gnps-tools

The version included in this repository was accessed on 2024-11-07 and is reproduced here unchanged in order to ensure long-term reproducibility and traceability of the computational workflow used in this study.

All credit for the development of `customFunctions.R` belongs to Johannes Rainer and contributors to the xcms-gnps-tools project. The file is included solely to facilitate reproducibility of the analyses presented in this repository.

