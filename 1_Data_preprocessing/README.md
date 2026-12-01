# Data preprocessing

This folder contains the workflows used for the preprocessing of the South Atlantic DOM metabolomics dataset.

## Overview

The data preprocessing consists of three main steps:

1. **Conversion of RAW mass spectrometry files:** Original RAW files are converted into centroided mzML files using ProteoWizard (`msconvert`) and the vendor-supplied peak-picking algorithm. The corresponding R script identifies the RAW files and prepares the conversion command. The resulting mzML files are used as input for the subsequent preprocessing workflows.

2. **Full-scan data preprocessing:** The centroided full-scan data are processed locally using R and XCMS. The workflow includes chromatographic peak detection, retention-time alignment, peak grouping and quality assessment. Further details and instructions are provided in the [`FullMS`](FullMS/) folder.

3. **DDA data preprocessing:** The DDA data are processed independently using a dedicated workflow running on a high-performance computing cluster with SLURM. Further details and instructions are provided in the [`DDA`](DDA/) folder.

The scripts require the preparation of the input data and metadata folders as described in the respective README files.

## RAW file conversion using ProteoWizard

Before starting the Full MS and DDA preprocessing workflows, the original RAW mass spectrometry files must be converted into centroided mzML files using ProteoWizard (`msconvert`).

The script `1_Convert_RAW_to_mzML.R` facilitates this step by identifying the RAW files downloaded from MetaboLights, generating a text file containing their absolute paths, and preparing the corresponding ProteoWizard conversion command.

The conversion uses the vendor-supplied peak-picking algorithm (`peakPicking vendor`) and exports the resulting files in mzML format. The converted files are saved in the `1_Raw_data` directory and serve as input for the subsequent preprocessing workflows.

Before running the script, users must:
- Download the original RAW files from MetaboLights and place them in the `MetaboLights files` directory.
- Specify the local path to the ProteoWizard `msconvert.exe` executable in the script.
- Run the generated command in the Windows command prompt to perform the conversion.
