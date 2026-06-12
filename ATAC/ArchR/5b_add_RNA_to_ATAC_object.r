library(ArchR)
library(tidyverse)
library(BSgenome.Hsapiens.UCSC.hg38)
library(SingleCellExperiment)
library(schard)

# before starting a project we must set the ArchRGenome and default threads for parallelization.
# Setting default genome to Hg38.
addArchRGenome("hg38")

# Setting default number of Parallel threads to 16
addArchRThreads(threads = 16) 

archr_project_path = "/path/to/data/projects/hypersampling/data/ATAC/hypersampling_project"
proj = loadArchRProject(path = archr_project_path, showLogo = FALSE)
proj

# reads in h5ad as SCE using schard

start_time <- Sys.time()

# We use a simplified object (no .obsm, .obsp, .varm, .varp, .uns) since sceasy breaks otherwise...
simplified_multiome_RNA_adata_path = '/path/to/data/projects/hypersampling/data/GEX/objects/hypersampling_cell_state_annotated_12Nov2024___global_Multiome_only_minimal_obs.h5ad'
rna = schard::h5ad2sce(simplified_multiome_RNA_adata_path)
rna

end_time <- Sys.time()
# Calculate and print the execution time
execution_time <- end_time - start_time
print(paste("Execution time: ", execution_time))

# We now need to ensure the gene features are in the right format for ArchR (with start and end coordinates)
# read in CellRanger h5 data for rowRanges data
rna_forRowRanges <- import10xFeatureMatrix(
    input = c("./exemplar/filtered_feature_bc_matrix.h5"), # an example 10X Multiome (RNA + ATAC) RNA library
    names = c("HCAHeartST11350194_HCAHeartST11445771")
   )

rna_forRowRanges

rowRanges(rna_forRowRanges)

# We can see that the index of the rna_forRowRanges object is gene symbols, let's convert it to ensembl IDs to match the RNA object
# Extract Ensembl IDs from rowRanges
#ensembl_ids <- rowRanges(rna_forRowRanges)$id

# Set the Ensembl IDs as row names of the rna_forRowRanges object
#rownames(rna_forRowRanges) <- ensembl_ids

# Check the first few row names to confirm
#head(rownames(rna_forRowRanges))

print("Check both have gene names as index")
rownames(rna)[1:10]

rownames(rna_forRowRanges)[1:10]

# identify shared genes
shared_genes = intersect(rownames(rna_forRowRanges),rownames(rna))

private_to_rna_forRowRanges <- setdiff(rownames(rna_forRowRanges), rownames(rna))
private_to_rna <- setdiff(rownames(rna), rownames(rna_forRowRanges))
cat("Number of shared genes:", length(shared_genes), "\n")
cat("Number of genes private to rna_forRowRanges:", length(private_to_rna_forRowRanges), "\n")
cat("Number of genes private to rna:", length(private_to_rna), "\n")

start_time <- Sys.time()

# subset shared genes
rna = rna[shared_genes,]
print(dim(rna))

rna_forRowRanges = rna_forRowRanges[shared_genes,]
print(dim(rna_forRowRanges))

end_time <- Sys.time()

# Calculate and print the execution time
execution_time <- end_time - start_time
print(paste("Execution time: ", execution_time))

rowRanges(rna) <- rowRanges(rna_forRowRanges)
rna

# add barcode column
colData(rna)$cellbarcode = strsplit(colnames(rna), split = paste0(colData(rna)$combinedID,"_")) %>% lapply(function(x){x[2]}) %>% unlist()

# rename cell names to be matched with ArchR object
colnames(rna) = paste0(colData(rna)$combinedID,'#',colData(rna)$cellbarcode)
colnames(rna)[1:6]

# Check the format matches the ArchR project
head(proj$cellNames)

shared_cells <- intersect(proj$cellNames, colnames(rna))
num_shared_cells <- length(shared_cells)
cat("Number of shared cells:", num_shared_cells, "\n")

private_to_proj <- setdiff(proj$cellNames, colnames(rna))
num_private_to_proj <- length(private_to_proj)
cat("Number of cells private to proj:", num_private_to_proj, "\n")

private_to_rna <- setdiff(colnames(rna), proj$cellNames)
num_private_to_rna <- length(private_to_rna)
cat("Number of cells private to rna:", num_private_to_rna, "\n")

cat("Summary:\n")
cat("Shared cells:", num_shared_cells, "\n")
cat("Private cells in proj:", num_private_to_proj, "\n")
cat("Private cells in rna:", num_private_to_rna, "\n")

# Inspect the SCE object which should now be in correct format
rna

proj <- addGeneExpressionMatrix(input = proj, seRNA = rna, force = TRUE)
proj

saveArchRProject(ArchRProj = proj, outputDirectory = archr_project_path, load = FALSE)

print("Saved.")
