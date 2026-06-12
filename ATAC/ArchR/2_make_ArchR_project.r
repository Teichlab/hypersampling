library(ArchR)
library(tidyverse)

addArchRGenome("hg38")

addArchRThreads(threads = 16)

# Define the directory path
arrow_files_path <- "/path/to/data/projects/hypersampling/data/ATAC/arrow_files"

# Create a collection of the files in the specified directory
ArrowFiles <- list.files(path = arrow_files_path, full.names = TRUE)

# Display the collected files
ArrowFiles


proj <- ArchRProject(
  ArrowFiles = ArrowFiles, 
  outputDirectory = "/path/to/data/projects/hypersampling/data/ATAC/hypersampling_project",
  copyArrows = FALSE, #This is recommended so that if you modify the Arrow files you have an original copy for later usage.
    threads = getArchRThreads()
)
print("Project made :)")

print("Inspect project...")
print(proj)

print("Colnames...)")
colnames(proj@cellColData)

print("Plots...)")
# TSS enrichment score
p1 <- plotGroups(
    ArchRProj = proj, 
    groupBy = "Sample", 
    colorBy = "cellColData", 
    name = "TSSEnrichment",
    plotAs = "violin",
    alpha = 0.4,
    addBoxPlot = TRUE
   )
p1

p2 <- plotGroups(
    ArchRProj = proj, 
    groupBy = "Sample", 
    colorBy = "cellColData", 
    name = "log10(nFrags)",
    plotAs = "violin",
    alpha = 0.4,
    addBoxPlot = TRUE
   )
p2

plotPDF(p1,p2, name = "QC-Sample-Statistics.pdf", ArchRProj = proj, addDOC = FALSE, width = 12, height = 5)

print("Save the project...)")
saveArchRProject(ArchRProj = proj, outputDirectory = "/path/to/data/projects/hypersampling/data/ATAC/hypersampling_project", load = FALSE)
