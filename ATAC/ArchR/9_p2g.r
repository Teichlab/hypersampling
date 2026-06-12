developing <- FALSE

p2g_dir <- "/path/to/data/projects/hypersampling/data/ATAC/p2g"

library(ArchR)
library(tidyverse)
library(BSgenome.Hsapiens.UCSC.hg38)
library(SingleCellExperiment)
library(Seurat)

sessionInfo()

# before starting a project we must set the ArchRGenome and default threads for parallelization.
# Setting default genome to Hg38.
addArchRGenome("hg38")

# Setting default number of Parallel threads to 4
addArchRThreads(threads = 4) 

archr_project_path = '/path/to/data/projects/hypersampling/data/ATAC/hypersampling_project'
proj = loadArchRProject(path = archr_project_path)
proj

table(proj$cell_type_12Nov2024)

table(proj$cell_state_12Nov2024)

# Path for the CSV file
csv_filename <- file.path(p2g_dir, 'global.csv')

# Check if the CSV file already exists
if(file.exists(csv_filename)) {
    print("Output already exists.")
} else {
    print("Computing latent space...")
    proj <- addIterativeLSI(
        ArchRProj = proj,  # Use proj, not proj_sub
        useMatrix = "TileMatrix", 
        name = "IterativeLSI", 
        iterations = 2, 
        clusterParams = list(
            resolution = c(0.2), 
            sampleCells = 10000, 
            n.start = 10
        ), 
        varFeatures = 25000, 
        dimsToUse = 1:30,
        force = TRUE
    )
    print("Computing latent space...DONE")
    print("Computing p2g links...")
    proj <- addPeak2GeneLinks(
        ArchRProj = proj,
        reducedDims = "IterativeLSI",
        useMatrix = "GeneExpressionMatrix"
    )
    print("Computing p2g links...DONE")

    print("Extracting matrix as df...")
    p2geneDF <- metadata(proj@peakSet)$Peak2GeneLinks
    p2geneDF$geneName <- mcols(metadata(p2geneDF)$geneSet)$name[p2geneDF$idxRNA]
    p2geneDF$peakName <- (metadata(p2geneDF)$peakSet %>% {paste0(seqnames(.), "_", start(.), "-", end(.))})[p2geneDF$idxATAC]
    p2geneDF$geneName <- as.character(p2geneDF$geneName)

    # save the dataframe
    write.csv(p2geneDF, csv_filename, row.names = FALSE)
    print("Extracting matrix as df...DONE")
}

count_threshold <- 50 # cell types with < this amount will not have p2g calculated (and probably don't have reliable ATAC profiles)

# Blacklist
#celltypes_blacklist <- c("MacrophagesLipidAssociated")
celltypes_blacklist <- c()

# Directory for ArchR project subsets
subset_dir <- '/path/to/data/projects/hypersampling/data/ATAC/project_subsets'

labels <- c('cell_type_12Nov2024','cell_state_12Nov2024')

for(label in labels) {
    celltypes <- unique(proj@cellColData[[label]]) # Get list of cell types for the current label

    # Count the number of cells for each cell type
    celltype_counts <- table(proj@cellColData[[label]])

    # Create a directory for the current label within p2g_dir if it doesn't exist
    label_dir <- file.path(p2g_dir, label)
    if(!dir.exists(label_dir)) {
        dir.create(label_dir, recursive = TRUE)
    }

    for(celltype in celltypes){
        print(paste0("##### ", celltype, " #####"))

        # Skip blacklisted celltypes
        if(celltype %in% celltypes_blacklist) {
            print(paste0("Skipping since ", celltype, "is in blacklist"))
            next
        }

        # Skip cell types with fewer than X cells
        if(celltype_counts[celltype] < count_threshold) {
            print(paste0("Skipping since under ", count_threshold, " cells for ", celltype))
            next
        }

        # Path for the CSV file within the label-specific directory in p2g_dir
        csv_filename <- file.path(label_dir, paste0(celltype, '.csv'))

        # Check if the CSV file already exists and skip this iteration if it does
        if(file.exists(csv_filename)) {
            print(paste0("Skipping processing for ", celltype, ": CSV file already exists."))
            next
        }

        # Path for the subset project
        celltype_dir <- file.path(subset_dir, label, celltype)
        if(!dir.exists(celltype_dir)) {
            dir.create(celltype_dir, recursive = TRUE)
        }

        # Check if the subset project already exists to avoid reprocessing
        subset_proj_path <- file.path(celltype_dir, "ArchRSubset")
        if(dir.exists(subset_proj_path)) {
            print(paste0("Skipping processing for ", celltype, ": Subset project already exists."))
            next
        }

        print("Subsetting project...")
        idxSample <- BiocGenerics::which(proj@cellColData[[label]] == celltype)
        cellsSample <- proj$cellNames[idxSample]

        
        # Subset the ArchR project by cell indexes (if this works it's far faster, but it doesn't - I get an overwrite .rds error)
        proj_sub <- proj[cellsSample, ]
        
        # Or...subset the ArchR project and make a whole new project with new arrow files etc.
        #proj_sub <- subsetArchRProject(
        #    ArchRProj = proj, 
        #    cells = cellsSample, 
        #    outputDirectory = celltype_dir, 
        #    force = TRUE
        #)

        # Skip further processing if in developing stage
        if(developing) {
            next
        }

        # Adds latent space to the subset
        print("Computing latent space (LSI)...")
        proj_sub <- addIterativeLSI(
            ArchRProj = proj_sub,
            useMatrix = "TileMatrix", 
            name = "IterativeLSI", 
            iterations = 2, 
            clusterParams = list(
                resolution = c(0.2), 
                sampleCells = 10000, 
                n.start = 10
            ), 
            varFeatures = 25000, 
            dimsToUse = 1:30,
            force = TRUE
        )
        print("Computing latent space (LSI)...DONE")
        print('Making p2g linkages...')
        proj_sub <- addPeak2GeneLinks(
            ArchRProj = proj_sub,
            reducedDims = "IterativeLSI",
            useMatrix = "GeneExpressionMatrix",
            cellsToUse = NULL
        )
        print('Making p2g linkages...DONE')

        print('Extracting and saving...')
        p2geneDF <- metadata(proj_sub@peakSet)$Peak2GeneLinks
        p2geneDF$geneName <- mcols(metadata(p2geneDF)$geneSet)$name[p2geneDF$idxRNA]
        p2geneDF$peakName <- (metadata(p2geneDF)$peakSet %>% {paste0(seqnames(.), "_", start(.), "-", end(.))})[p2geneDF$idxATAC]
        p2geneDF$geneName <- as.character(p2geneDF$geneName)

        # Save the dataframe
        write.csv(p2geneDF, csv_filename, row.names = FALSE)
        print('Extracting and saving...DONE')

        # Delete the subset project folder after extracting p2g links
        unlink(celltype_dir, recursive = TRUE, force = TRUE)

        # Clear the proj_sub object from memory
        rm(proj_sub)
        gc()  # garbage collect
    }
}

print("Done :)")
