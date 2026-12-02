# Technical replicate assessment

This repository contains the code used to evaluate the reproducibility of technical triplicate injections and to assess the influence of technical factors on sample distribution.

## Workflow

The workflow includes:

- Identification of samples showing high dispersion among technical triplicates using distances to sample centroids in Bray–Curtis PCoA space.
- Evaluation of the impact of removing highly and  dispersed samples and averaging technical triplicates.
- Assessment of the influence of evaporation status, in-lab operator, and sampling latitude on sample distribution.

## Scripts

### 1_Technical_replicates.R

Technical replicate assessment, outlier detection, and comparison of PCoA structures before and after filtering or averaging replicates.

### 2_Operator_A_alone.R

Evaluation of technical and environmental covariates using only samples processed by operator A.

### 3_Operator_B_alone.R

Evaluation of technical and environmental covariates using only samples processed by operator B.

## Input files

- `MS1_feature_table_processed_imputed.txt`
- `Metadata.txt`
- `MS1_feature_table_positive.txt`
All the files are downloaded directly in the script form MetaboLights.

## Output files

- `PCoA_Distance_to_centroid.pdf`
- `Figure_SX_PCoA_processing.pdf`
- `Figure_SX_PCoA_covariantsAf.pdf`
- `Figure_SX_PCoA_covariantsBf.pdf`
  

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


