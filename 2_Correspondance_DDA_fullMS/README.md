# Correspondence between Full-scan and DDA datasets

This folder contains the code used to link together the Full-scan and DDA datasets using the R package **metabCombiner**.

The workflow follows the methodology described in the official metabCombiner vignette:

https://www.bioconductor.org/packages/release/bioc/vignettes/metabCombiner/inst/doc/metabCombiner_vignette.html

## Input files

The workflow requires two feature tables generated during the preprocessing step:

* `MS1_feature_table_positive.txt`
* `DDAfeature_table_positive.txt`

These files are directly downloaded in the code. All data are available through MetaboLights (https://www.ebi.ac.uk/metabolights/MTBLS14508).


## Output files

Quality control figures are saved in:

`2_Quality_graphs`

Correspondence tables are saved in:

`3_Output_files`

## Notes

This workflow was used to establish correspondences between features detected in the Full-scan and DDA datasets prior to downstream analyses.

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
