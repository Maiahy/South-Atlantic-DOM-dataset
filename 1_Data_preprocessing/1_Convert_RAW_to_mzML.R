
#Conversion of raw mass spectrometry files to mzML 


####1) Download the data and prepare the environment ####
#Define the main path
library(here)
base_path <- here()

#Define the sub-paths
raw_data_path <- file.path(base_path, "1_Raw_data")
metabolights_path <- file.path(base_path, "MetaboLights files")
output_path <- file.path(base_path, "2_Output_files")

#Create the directories
# <!> The original RAW files must be downloaded from MetaboLights and placed in "MetaboLights files" before running this script <!> 
dir.create(raw_data_path, recursive = TRUE, showWarnings = FALSE)
dir.create(output_path, recursive = TRUE, showWarnings = FALSE)

####2) Create a list of the raw files ####

#Create a list of the raw files
raw_files <- list.files(
  metabolights_path,
  pattern = "\\.raw$",
  full.names = TRUE,
  ignore.case = TRUE
)

#Create a text file containing this list with the absolute path
list_file <- file.path(output_path, "RAW_file_list.txt")
writeLines(
  normalizePath(raw_files, winslash = "\\"),
  list_file
)

####3) Convert with ProteoWizard ####

# <!> You need to specify the path of the ProteoWizard executable, it changes from computer to computer.
proteowizard <- "C:/PATH_TO_PROTEOWIZARD/msconvert.exe"

#Build the conversion command
command <- paste(
  shQuote(proteowizard),
  "--filelist", shQuote(list_file),
  '--filter "peakPicking vendor"',
  "--mzML",
  "-o", shQuote(raw_data_path)
)

#Print the command!
cat("\nRun the following command in the Windows command prompt:\n\n")
cat(command, "\n") #You can now run ProteoWizard with this command and execute the Pre-processing scripts!
