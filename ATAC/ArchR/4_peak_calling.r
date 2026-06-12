library(ArchR)
library(tidyverse)
library(BSgenome.Hsapiens.UCSC.hg38)

# before starting a project we must set the ArchRGenome and default threads for parallelization.
# Setting default genome to Hg38.
addArchRGenome("hg38")

# Setting default number of Parallel threads to 16
addArchRThreads(threads = 16) 

archr_project_path = "/path/to/data/projects/hypersampling/data/ATAC/hypersampling_project"
proj = loadArchRProject(path = archr_project_path, showLogo = FALSE)
proj

# Number of cells in your project
num_cells = dim(getCellColData(proj))[1]
print("Number of cells in project")
print(num_cells)

print("Creating pseudo-bulk replicates...")

start_time <- Sys.time()

# Randomly assign labels '1', '2', or '3' to each cell
# 'replace = TRUE' allows for the same label to be assigned more than once
proj$dummy_Sample = sample(c("1", "2", "3"), size = num_cells, replace = TRUE)

proj = addGroupCoverages(ArchRProj = proj,
                         groupBy = "cell_state_12Nov2024",
                         sampleLabels = "dummy_Sample",
                        minReplicates = 3,
                        maxReplicates = 3,
                         minCells = 300,
                      maxCells = 1000,
                         maxFragments = 25 * 10^7,
                        force = TRUE)

end_time <- Sys.time()
print("Creating pseudo-bulk replicates...Finished. Time taken:")
end_time - start_time


print("Calling peaks...")

start_time <- Sys.time()

proj <- addReproduciblePeakSet(
    ArchRProj = proj, 
    groupBy = "cell_state_12Nov2024", 
    threads = 16,
    reproducibility = "2",
)

end_time <- Sys.time()

print("Calling peaks...Finished. Time taken:")
end_time - start_time

print("Adding peak matrix to project...")
proj = addPeakMatrix(proj)

print("Saving project...")
saveArchRProject(ArchRProj = proj, outputDirectory = archr_project_path, load = FALSE)

print("Finished :)")