#!/usr/bin/env python3
"""040: WASP setup — SNP dirs, run_wasp.sh wrapper, SLURM scripts."""

import os, gzip
import numpy as np
import pandas as pd

from pipeline_config import (CFG, get_donors, bam_path, results_path,
                              print_header, print_done)


def write_run_wasp(out_path):
    """Write the run_wasp.sh wrapper."""
    script = f"""#!/bin/bash
set -euo pipefail
INPUT_BAM=$1; MODALITY=$2; SNP_DIR=$3; OUTPUT_BAM=$4; TMP_DIR=$5

FIND_SNPS="{CFG['WASP_SCRIPTS']}/find_intersecting_snps.py"
FILTER_READS="{CFG['WASP_SCRIPTS']}/filter_remapped_reads.py"
REF_FASTA="{CFG['REF_FASTA']}"
STAR_INDEX="{CFG['STAR_INDEX']}"

mkdir -p "$TMP_DIR" "$(dirname "$OUTPUT_BAM")"
BASENAME=$(basename "$INPUT_BAM" .bam)
WASP_INPUT="$INPUT_BAM"

if [ "$MODALITY" == "atac" ]; then
    WASP_INPUT="$TMP_DIR/${{BASENAME}}.se.bam"
    python -c "
import pysam
inp = pysam.AlignmentFile('$INPUT_BAM', 'rb')
out = pysam.AlignmentFile('$TMP_DIR/${{BASENAME}}.se.bam', 'wb', header=inp.header)
for read in inp:
    if read.flag & 64: read.query_name += '/1'
    elif read.flag & 128: read.query_name += '/2'
    read.flag = read.flag & ~(1|2|8|32|64|128)
    read.next_reference_id = -1; read.next_reference_start = -1; read.template_length = 0
    out.write(read)
inp.close(); out.close()
"
    samtools sort -o "$TMP_DIR/${{BASENAME}}.se.sorted.bam" "$WASP_INPUT"
    mv "$TMP_DIR/${{BASENAME}}.se.sorted.bam" "$WASP_INPUT"
    samtools index "$WASP_INPUT"
fi

python "$FIND_SNPS" --is_sorted --output_dir "$TMP_DIR" --snp_dir "$SNP_DIR" "$WASP_INPUT"
WASP_BASENAME=$(basename "$WASP_INPUT" .bam)
TO_REMAP="$TMP_DIR/${{WASP_BASENAME}}.to.remap.bam"
REMAP_FQ="$TMP_DIR/${{WASP_BASENAME}}.remap.fq.gz"
N_REMAP=$(samtools view -c "$TO_REMAP" 2>/dev/null || echo "0")

if [ "$N_REMAP" -eq 0 ]; then
    cp "$INPUT_BAM" "$OUTPUT_BAM"; samtools index "$OUTPUT_BAM"; rm -rf "$TMP_DIR"; exit 0
fi

REMAPPED="$TMP_DIR/${{WASP_BASENAME}}.remapped.bam"
if [ "$MODALITY" == "gex" ]; then
    STAR --runMode alignReads --genomeDir "$STAR_INDEX" --readFilesIn "$REMAP_FQ" \\
        --readFilesCommand zcat --outSAMtype BAM SortedByCoordinate \\
        --outSAMattributes NH HI NM MD --outFilterMultimapNmax 20 --outSAMmultNmax 1 \\
        --alignSJoverhangMin 8 --alignSJDBoverhangMin 1 --outFilterMismatchNmax 999 \\
        --outFilterMismatchNoverReadLmax 0.04 --alignIntronMin 20 --alignIntronMax 1000000 \\
        --alignMatesGapMax 1000000 --outFileNamePrefix "$TMP_DIR/star_" --outStd Log --runThreadN 2
    mv "$TMP_DIR/star_Aligned.sortedByCoord.out.bam" "$REMAPPED"
elif [ "$MODALITY" == "atac" ]; then
    bwa mem -M -t 2 "$REF_FASTA" "$REMAP_FQ" | samtools view -bS -F 2308 - | samtools sort -@ 2 -o "$REMAPPED"
fi
samtools index "$REMAPPED"

python "$FILTER_READS" "$TO_REMAP" "$REMAPPED" "$TMP_DIR/${{WASP_BASENAME}}.filtered.bam"

samtools merge "$TMP_DIR/${{WASP_BASENAME}}.merged.bam" \\
    "$TMP_DIR/${{WASP_BASENAME}}.keep.bam" "$TMP_DIR/${{WASP_BASENAME}}.filtered.bam"
samtools sort -o "$OUTPUT_BAM" "$TMP_DIR/${{WASP_BASENAME}}.merged.bam"
samtools index "$OUTPUT_BAM"

N_IN=$(samtools view -c "$INPUT_BAM"); N_OUT=$(samtools view -c "$OUTPUT_BAM")
echo "$MODALITY: $N_IN -> $N_OUT reads (removed $((N_IN - N_OUT)))"
rm -rf "$TMP_DIR"
"""
    with open(out_path, "w") as f:
        f.write(script)
    os.chmod(out_path, 0o755)


def main():
    print_header("040: WASP Setup")
    OUT = results_path("wasp")
    SNP_BASE = results_path("wasp", "snps")
    BAM_OUT = results_path("wasp", "bams")
    os.makedirs(os.path.join(OUT, "logs"), exist_ok=True)

    geno_df = pd.read_csv(os.path.join(results_path("genotype"), "genotype_matrix.tsv"), sep="\t")
    donors = get_donors()
    print(f"Donors: {len(donors)}")

    # 1. Per-donor WASP SNP directories
    print("Creating SNP directories...")
    for donor in donors:
        het = geno_df[geno_df[donor] == 1][["chr", "pos", "ref", "alt"]]
        donor_dir = os.path.join(SNP_BASE, donor)
        os.makedirs(donor_dir, exist_ok=True)
        n = 0
        for chrom, group in het.groupby("chr"):
            with gzip.open(os.path.join(donor_dir, f"{chrom}.snps.txt.gz"), "wt") as f:
                for _, row in group.sort_values("pos").iterrows():
                    if pd.notna(row["ref"]) and pd.notna(row["alt"]):
                        f.write(f"{int(row['pos']) - 1}\t{row['ref']}\t{row['alt']}\n")
                        n += 1
        print(f"  {donor}: {n} het sites")

    # 2. Write run_wasp.sh
    wrapper = os.path.join(OUT, "run_wasp.sh")
    write_run_wasp(wrapper)

    # 3. Generate commands
    gex_cmds, atac_cmds = [], []
    for donor in donors:
        snp_dir = os.path.join(SNP_BASE, donor)
        for mod in ["gex", "atac"]:
            bam_in = bam_path(donor, mod)
            if bam_in is None:
                continue
            bam_out = os.path.join(BAM_OUT, f"{donor}_{mod}.wasp.bam")
            tmp = os.path.join(OUT, "tmp", f"{donor}_{mod}")
            cmd = f"bash {wrapper} {bam_in} {mod} {snp_dir} {bam_out} {tmp}"
            (gex_cmds if mod == "gex" else atac_cmds).append(cmd)

    # 4. Write SLURM scripts
    for label, cmds, cores in [("gex", gex_cmds, CFG["WASP_GEX_CORES"]),
                               ("atac", atac_cmds, CFG["WASP_ATAC_CORES"])]:
        cmd_file = os.path.join(OUT, f"commands_{label}.txt")
        with open(cmd_file, "w") as f:
            f.write("\n".join(cmds) + "\n")

        script = f"""#!/bin/bash
#SBATCH -p {CFG['WASP_PARTITION']}
#SBATCH -A {CFG['WASP_ACCOUNT']}
#SBATCH --array=1-{len(cmds)}
#SBATCH -c {cores}
#SBATCH -t {CFG['WASP_TIME']}
#SBATCH -J WASP_{label}
#SBATCH -e {OUT}/logs/wasp_{label}.%A_%a.e
#SBATCH -o {OUT}/logs/wasp_{label}.%A_%a.o
#SBATCH --mail-user={CFG['SLURM_EMAIL']}

eval "$(conda shell.bash hook)"
conda activate {CFG['CONDA_ENV']}
cmd=$(sed -n "${{SLURM_ARRAY_TASK_ID}}p" {cmd_file})
echo "Task $SLURM_ARRAY_TASK_ID: $cmd"
eval "$cmd"
"""
        with open(os.path.join(OUT, f"WASP_{label}.sh"), "w") as f:
            f.write(script)

    print(f"\nWASP commands: {len(gex_cmds)} GEX, {len(atac_cmds)} ATAC")
    print_done("040: WASP Setup", OUT)


if __name__ == "__main__":
    main()
