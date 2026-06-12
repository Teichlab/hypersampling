#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ArchR)
  library(data.table)
})

cell_type     <- Sys.getenv("CELL_TYPE")
cell_type_key <- Sys.getenv("CELL_TYPE_KEY")
base_dir      <- Sys.getenv("BASE_DIR", "./results/chrombpnet")
archr_project_path <- Sys.getenv("ARCHR_PROJECT")
if (archr_project_path == "") {
  stop("ARCHR_PROJECT must be set. Source config.sh before running.")
}

# Multi threading
addArchRThreads(threads = 4)

if (cell_type == "" || cell_type_key == "") {
  stop("CELL_TYPE and CELL_TYPE_KEY must be set. Source config.sh before running.")
}

cat(sprintf("Cell type:     %s\n", cell_type))
cat(sprintf("Cell type key: %s\n", cell_type_key))
cat(sprintf("Output dir:    %s\n", base_dir))

proj <- loadArchRProject(path = archr_project_path)

all_labels <- getCellColData(proj, cell_type_key)[[1]]
target_cells <- getCellNames(proj)[all_labels == cell_type]
cat(sprintf("Cells matching '%s': %d\n", cell_type, length(target_cells)))

if (length(target_cells) == 0) {
  stop("No cells found. Check CELL_TYPE and CELL_TYPE_KEY.")
}

target_cells <- unique(as.character(target_cells))

arrows <- getArrowFiles(proj)
cat(sprintf("Arrow files: %d\n", length(arrows)))

dir.create(base_dir, recursive = TRUE, showWarnings = FALSE)
tmp_unsorted <- file.path(base_dir, paste0(cell_type, "__unsorted.tsv"))
outfile      <- file.path(base_dir, paste0(cell_type, "__sorted.tsv"))

if (file.exists(tmp_unsorted)) file.remove(tmp_unsorted)
if (file.exists(outfile)) file.remove(outfile)

total_frags <- 0L

for (arrow in arrows) {
  message("Processing: ", basename(arrow))
  frags <- getFragmentsFromArrow(arrow)

  rg <- as.character(S4Vectors::mcols(frags)$RG)
  keep <- !is.na(rg) & rg %chin% target_cells
  n_keep <- sum(keep)

  if (n_keep == 0L) {
    rm(frags, rg, keep)
    gc(verbose = FALSE)
    next
  }

  frags_sub <- frags[keep]
  dt <- data.table(
    chr   = as.character(GenomicRanges::seqnames(frags_sub)),
    start = BiocGenerics::start(frags_sub),
    end   = BiocGenerics::end(frags_sub)
  )

  fwrite(
    dt,
    file = tmp_unsorted,
    sep = "\t",
    col.names = FALSE,
    append = TRUE,
    quote = FALSE
  )

  total_frags <- total_frags + n_keep
  cat(sprintf("  %s: %d fragments\n", basename(arrow), n_keep))

  rm(frags, rg, keep, frags_sub, dt)
  gc(verbose = FALSE)
}

cat(sprintf("Total fragments written (unsorted): %d\n", total_frags))

sort_cmd <- sprintf(
  "LC_ALL=C sort -k1,1 -k2,2n -T %s %s > %s",
  shQuote(base_dir),
  shQuote(tmp_unsorted),
  shQuote(outfile)
)
cat("Sorting with system sort...\n")
status <- system(sort_cmd)

if (status != 0) {
  stop("External sort failed.")
}

file.remove(tmp_unsorted)
cat(sprintf("Written: %s (%.1f MB)\n", outfile, file.size(outfile) / 1e6))
