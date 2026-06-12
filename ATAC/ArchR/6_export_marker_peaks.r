library(ArchR)
library(tidyverse)
library(BSgenome.Hsapiens.UCSC.hg38)
library(SingleCellExperiment)

# before starting a project we must set the ArchRGenome and default threads for parallelization.
# Setting default genome to Hg38.
addArchRGenome("hg38")

# Setting default number of Parallel threads to 4
addArchRThreads(threads = 4) 

archr_project_path = '/path/to/data/projects/hypersampling/data/ATAC/hypersampling_project'
proj = loadArchRProject(path = archr_project_path)
proj

cell_label <- "cell_state_12Nov2024"
output_dir <- paste0("/path/to/data/projects/hypersampling/data/ATAC/marker_peaks/", cell_label, "/")

# Check if the .rds file exists
rds_file <- paste0(output_dir,"MarkerPeaks___", cell_label, ".rds")
if (file.exists(rds_file)) {
    markerPeaks <- readRDS(rds_file)
} else {
    # Assuming 'proj' is defined and is an ArchRProject
    markerPeaks <- getMarkerFeatures(
        ArchRProj = proj, 
        useMatrix = "PeakMatrix", 
        groupBy = cell_label,
        bias = c("TSSEnrichment", "log10(nFrags)"),
        testMethod = "wilcoxon"
    )
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    saveRDS(markerPeaks, file = rds_file)
}

# Export assays, rowData, and colData only if they don't exist
assay_names <- assayNames(markerPeaks)
csv_files_exist <- all(sapply(assay_names, function(name) file.exists(paste0(output_dir, name, "_data.csv")))) &&
                   file.exists(paste0(output_dir, "row_data.csv")) &&
                   file.exists(paste0(output_dir, "col_data.csv"))

if (!csv_files_exist) {
    for (name in assay_names) {
        write.csv(assay(markerPeaks, name), paste0(output_dir, name, "_data.csv"))
    }
    write.csv(as.data.frame(rowData(markerPeaks)), paste0(output_dir, "row_data.csv"))
    write.csv(as.data.frame(colData(markerPeaks)), paste0(output_dir, "col_data.csv"))
}

cell_label <- "cell_type_12Nov2024"
output_dir <- paste0("/path/to/data/projects/hypersampling/data/ATAC/marker_peaks/", cell_label, "/")

# Check if the .rds file exists
rds_file <- paste0(output_dir,"MarkerPeaks___", cell_label, ".rds")
if (file.exists(rds_file)) {
    markerPeaks <- readRDS(rds_file)
} else {
    # Assuming 'proj' is defined and is an ArchRProject
    markerPeaks <- getMarkerFeatures(
        ArchRProj = proj, 
        useMatrix = "PeakMatrix", 
        groupBy = cell_label,
        bias = c("TSSEnrichment", "log10(nFrags)"),
        testMethod = "wilcoxon"
    )
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    saveRDS(markerPeaks, file = rds_file)
}

# Export assays, rowData, and colData only if they don't exist
assay_names <- assayNames(markerPeaks)
csv_files_exist <- all(sapply(assay_names, function(name) file.exists(paste0(output_dir, name, "_data.csv")))) &&
                   file.exists(paste0(output_dir, "row_data.csv")) &&
                   file.exists(paste0(output_dir, "col_data.csv"))

if (!csv_files_exist) {
    for (name in assay_names) {
        write.csv(assay(markerPeaks, name), paste0(output_dir, name, "_data.csv"))
    }
    write.csv(as.data.frame(rowData(markerPeaks)), paste0(output_dir, "row_data.csv"))
    write.csv(as.data.frame(colData(markerPeaks)), paste0(output_dir, "col_data.csv"))
}