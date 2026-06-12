#!/bin/bash

# To run:
# iinit  # initialize iRODS if not already done
# bsub < 2_run_souporcell.sh
#
# Memory requirement and runtime depends on .bam file sizes.
# Have succesfully tested 30-80GB memory allocation with the latter tested for 250GB merged bam files.
# Merging of GEX and BAM files is additive, but file is not loaded into memory.
# Runtime ranging ~1-5 days per job.

# LSF configuration
##_BSUB -J Souporcell_array[1-64]%100   #job name AND job array matching number of entries in .csv files list, % max consecutive jobs.
##BSUB -J Souporcell_array[1-14]
#BSUB -J Souporcell_array[10]  # cellbender 022 path
#BSUB -n 8                #number of cores
#BSUB -q basement             # queue
#BSUB -R "select[mem>110000] rusage[mem=110000] span[hosts=1]"
#BSUB -M 110000
#BSUB -o logs/output_%J_%I.out #output. %J is job-id %I is job-array index
#BSUB -e logs/error_%J_%I.err


# Load software
module load /software/modules/cellgen/samtools/1.19.2  # samtools
module load /software/modules/ISG/singularity/3.11.4  # singularity

mkdir -p logs  # for logs per job

# Specify paths to genome used for alignment and common variant files for Souporcell.
genome_fa=/path/to/refdata/refdata-gex-GRCh38-2020-A/fasta/genome.fa
variant_vcf=/path/to/data/souporcell/panfetal-donor/souporcell/common_variants_grch38-2020-A.vcf


# Parse csv file for samples for nth entry, corresponding to jobarray id
# ------------------------------------------------

# job csv file over which the LSF job array is computed
# 3 columns csv-separated file: sample ID, iRODS, number of mixed samples
files="files/souporcell_samples.csv"

# off by one in line number due to header being included in csv file.
# Make sure array specification does not overflow;
# max array range should be number of entries: lines - 1.
csv_line=$((LSB_JOBINDEX + 1))

# Parse nth line of comma separated file
sample_id=`head -n $csv_line $files | tail -n1 | awk -F',' '{print $1}'`
irods_path=`head -n $csv_line $files | tail -n1 | awk -F',' '{print $2}'`
k_mix=`head -n $csv_line $files | tail -n1 | awk -F',' '{print $3}'`


# Transfer sample-specific data from iRODS
# --------------------------------------------------
echo $sample_id
echo "Downloading files from iRODS..."

mkdir -p data/$sample_id


# ATAC BAM files
# K: checksum, f: force overwrite of existing file
iget -Kf ${irods_path}/atac_possorted_bam.bam data/$sample_id/
iget -Kf ${irods_path}/atac_possorted_bam.bam.bai data/$sample_id/

# Gene expression BAM files
iget -Kf ${irods_path}/gex_possorted_bam.bam data/$sample_id/
iget -Kf ${irods_path}/gex_possorted_bam.bam.bai data/$sample_id/

# Barcode counts from CellRanger
# iget -r -Kf ${irods_path}/filtered_feature_bc_matrix data/$sample_id/

# Get barcode file from CellBender, @Kazumasa
#cp -f /path/to/data/soupremoved/cellbender020/$sample_id/${sample_id}_cellbender_out_cell_barcodes.csv data/$sample_id/
cp -f /path/to/data/soupremoved/cellbender022/$sample_id/${sample_id}_cellbender_out_cell_barcodes.csv data/$sample_id/

# merge ATAC and gene expression BAM files
echo "Merging GEX and ATAC bam files..."
samtools merge -f -@ 8 data/$sample_id/gex_atac_possorted_bam.bam data/$sample_id/gex_possorted_bam.bam data/$sample_id/atac_possorted_bam.bam
samtools index -@ 8 data/$sample_id/gex_atac_possorted_bam.bam  # using 8 threads


# Souporcell run
# --------------------------------------------------

# # Run Souporcell on ATAC BAM file
# #-b data/$sample_id/filtered_feature_bc_matrix/barcodes.tsv.gz \
# echo "Running Souporcell on ATAC..."
# singularity exec --bind /nfs,/lustre /path/to/data/singularity/souporcell_latest.sif souporcell_pipeline.py \
#     -i data/$sample_id/atac_possorted_bam.bam \
#     -b data/$sample_id/${sample_id}_cellbender_out_cell_barcodes.csv \
#     -f $genome_fa \
#     -k $k_mix \
#     --common_variants $variant_vcf \
#     --no_umi True --skip_remap True \
#     -t 8 --min_alt 4 --min_ref 4 \
#     --ignore True \
#     --out_dir souporcell/$sample_id/ATAC
 
# # Run Souporcell on GEX BAM file
# #-b data/$sample_id/filtered_feature_bc_matrix/barcodes.tsv.gz \
# echo "Running Souporcell on GEX..."
# singularity exec --bind /nfs,/lustre /path/to/data/singularity/souporcell_latest.sif souporcell_pipeline.py \
#     -i data/$sample_id/gex_possorted_bam.bam \
#     -b data/$sample_id/${sample_id}_cellbender_out_cell_barcodes.csv \
#     -f $genome_fa \
#     -k $k_mix \
#     --common_variants $variant_vcf \
#     --no_umi True --skip_remap True \
#     -t 8 --min_alt 4 --min_ref 4 \
#     --ignore True \
#     --out_dir souporcell/$sample_id/GEX

# Run Souporcell on merged GEX+ATAC file
#-b data/$sample_id/filtered_feature_bc_matrix/barcodes.tsv.gz \
echo "Running Souporcell on GEX+ATAC..."
singularity exec --bind /nfs,/lustre /path/to/data/singularity/souporcell_latest.sif souporcell_pipeline.py \
    -i data/$sample_id/gex_atac_possorted_bam.bam \
    -b data/$sample_id/${sample_id}_cellbender_out_cell_barcodes.csv \
    -f $genome_fa \
    -k $k_mix \
    --common_variants $variant_vcf \
    --no_umi True --skip_remap True \
    -t 8 --min_alt 4 --min_ref 4 \
    --ignore True \
    --out_dir ./souporcell/$sample_id/GEX_ATAC


# Cleanup BAM files.
# -------------------------------------------
echo "Cleaning up data files..."

rm data/$sample_id/atac_possorted_bam.bam
rm data/$sample_id/atac_possorted_bam.bam.bai

rm data/$sample_id/gex_possorted_bam.bam
rm data/$sample_id/gex_possorted_bam.bam.bai

rm data/$sample_id/gex_atac_possorted_bam.bam
rm data/$sample_id/gex_atac_possorted_bam.bam.bai
