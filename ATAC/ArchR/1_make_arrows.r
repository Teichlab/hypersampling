library(ArchR)
library(tidyverse)

# before starting a project we must set the ArchRGenome and default threads for parallelization.
# Setting default genome to Hg38.
addArchRGenome("hg38")

# Setting default number of Parallel threads to 16
addArchRThreads(threads = 16)

# Specify the base path
base_path <- "/path/to/data/projects/hypersampling/data/ATAC/fragment_files"

# List all subdirectories (excluding the parent directory)
sub_dirs <- list.dirs(base_path, recursive = TRUE, full.names = TRUE)[-1]

# Extract the names of the subdirectories
sub_dir_names <- basename(sub_dirs)

# Construct the paths to "atac_fragments.tsv.gz" in each subdirectory
inputFiles <- file.path(sub_dirs, "atac_fragments.tsv.gz")

# Set the names of the inputFiles collection using the subdirectory names
names(inputFiles) <- sub_dir_names

# Print the named inputFiles collection
print(length(inputFiles))
inputFiles


getwd()

arrows_path <- "/path/to/data/projects/hypersampling/data/ATAC/arrow_files"

outputNames <- file.path(arrows_path, names(inputFiles))
print(length(outputNames))
outputNames

ArrowFiles <- createArrowFiles(
  inputFiles = inputFiles,
  sampleNames = names(inputFiles),
  outputNames = outputNames, 
  minTSS = 4, # Dont set this too high because you can always increase later
  minFrags = 1000, 
  addTileMat = TRUE,
  addGeneScoreMat = TRUE,
  force = TRUE
)

list.files(arrows_path)
