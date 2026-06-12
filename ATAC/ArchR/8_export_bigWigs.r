library('ArchR')

# before starting a project we must set the ArchRGenome and default threads for parallelization.
# Setting default genome to Hg38.
addArchRGenome("hg38")

# Setting default number of Parallel threads to 10
addArchRThreads(threads = 10) 

archr_project_path = '/path/to/data/projects/hypersampling/data/ATAC/hypersampling_project'
proj = loadArchRProject(path = archr_project_path)
proj

#label = 'cell_state_12Nov2024'

#getGroupBW(
#          ArchRProj = proj,
#          groupBy = label,
#          normMethod = "ReadsInTSS",
#          tileSize = 5,
#          maxCells = 10000,
#          ceiling = 4,
#          verbose = TRUE,
#          threads = getArchRThreads(),
#          logFile = createLogFile("getGroupBW_cell_state_12Nov2024")
#        )

label = 'cell_type_12Nov2024'

getGroupBW(
          ArchRProj = proj,
          groupBy = label,
          normMethod = "ReadsInTSS",
          tileSize = 5,
          maxCells = 50000,
          ceiling = 4,
          verbose = TRUE,
          threads = getArchRThreads(),
          logFile = createLogFile("getGroupBW_cell_type_12Nov2024")
        )
