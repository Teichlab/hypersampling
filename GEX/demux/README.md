# Donor demultiplexing by genotype

Computational assignment of pooled single-cell/single-nucleus profiles to donor
identities, implementing the "Read mapping and donor demultiplexing" subsection
of the Methods. Cells or nuclei from multiple donors of the same anatomical
region were pooled before library preparation; here they are clustered by
genotype with souporcell and the anonymous genotype clusters are resolved to
donor identities.

## Pipeline

1. `1_parseFileTable.ipynb` — parse the library metadata table; select pooled
   (multi-donor) Multiome libraries and, where available, single-donor reference
   libraries; write the per-sample job table (`files/souporcell_samples.csv`:
   sample ID, iRODS path, number of pooled donors) that drives the array job.
2. `2_run_souporcell.sh` — LSF array job: fetch the GEX and ATAC BAMs from iRODS,
   merge them with `samtools` so genotype-informative variants from both
   modalities contribute, and run souporcell (in a Singularity container) per
   pool against 1000 Genomes common variants (GRCh38), with `k` set to the
   number of pooled donors. Uses CellBender-filtered cell barcodes.
3. `2_run_souporcell_cellbender22.sh` — same as above for the subset of samples
   whose barcodes came from the CellBender v0.2.2 run (rather than v0.2.0); the
   only substantive difference is the barcode input path.
4. `4_compare_genotypesR.ipynb` — using GenotypeMixtures, compare the per-pool
   souporcell cluster genotypes (variant allele frequencies at shared sites)
   against single-donor reference libraries, and against clusters from other
   pools where no single-donor reference exists, producing cross-VAF comparison
   plots used for manual cluster-to-donor curation.
5. `5_match_genotypes.ipynb` — encode the manually curated cluster-to-donor map
   (informed by the comparison plots), apply it to the souporcell `clusters.tsv`
   outputs, set unassigned barcodes to NA, and write the combined per-barcode
   donor annotation table.

(There is no `3_` step; the numbering skips from 2 to 4.)

## Inputs

- Library metadata tables (`files/*.csv`), not included.
- Cell Ranger / Cell Ranger ARC GEX and ATAC BAMs (fetched from iRODS at runtime).
- CellBender-filtered cell barcodes per sample (from the QC pipeline; produced
  upstream in `../annotation`).
- Reference genome FASTA (GRCh38-2020-A) and 1000 Genomes common-variant VCF.
- Single-donor reference libraries where available.

## Outputs

- Per-pool souporcell output (`cluster_genotypes.vcf`, `clusters.tsv`).
- Cross-VAF genotype-comparison PDFs used for manual curation.
- A combined per-barcode donor annotation table
  (`annotation/souporcell_annot.csv.gz`) mapping each `combinedID_barcode` to a
  predicted donor and a singlet/doublet/unassigned status. This table is the
  hand-off to the QC/annotation pipeline, where it is read in
  `../annotation/5_add_donor_region_metadata.ipynb`.

## Software

- souporcell (run via Singularity 3.11.4)
- GenotypeMixtures (R; https://github.com/bjstewart1/GenotypeMixtures), with
  ggplot2, ggpubr, ggrastr, vcfR
- samtools v1.19.2
- CellBender v0.2.2 / v0.2.0 (barcode filtering, upstream)
- Cell Ranger v3.0.2 / Cell Ranger ARC v2.0.0 (mapping, upstream)
- Python: pandas, numpy
- Job scheduling: LSF (`bsub`); data transfer: iRODS (`iget`)

## Notes

- Not end-to-end runnable. Cluster paths have been replaced with `/path/to/...`
  placeholders, and the `files/*.csv` job/metadata tables and souporcell outputs
  are not distributed.
- The cluster-to-donor map in `5_match_genotypes.ipynb` is a hard-coded record
  of the manually curated assignment for this dataset; it is specific to these
  pools and cannot be regenerated without the souporcell outputs and comparison
  plots. Donor codes are anonymised identifiers.
- The output `souporcell_annot.csv.gz` is consumed downstream but is not itself
  committed to this repository; the annotation notebook that reads it therefore
  depends on a data file that is not provided here.
- The shell scripts target an LSF cluster with iRODS and Singularity; they
  cannot run as-is off that infrastructure.
