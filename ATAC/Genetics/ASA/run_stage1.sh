#!/bin/bash
#SBATCH -J scG_stage1
#SBATCH -e ./logs/stage1.%A.e
#SBATCH -o ./logs/stage1.%A.o
#SBATCH --mail-type=ALL

# Load Rocky Linux 8
. /etc/profile.d/modules.sh                # Leave this line (enables the module command)
module purge                               # Removes all modules still loaded
module load rhel8/default-icl              # REQUIRED - loads the basic environment

set -eo pipefail
source config.sh
mkdir -p ./logs
echo "Stage 1 started at: $(date)"
if [ -n "${FROM_STEP:-}" ]; then
    echo "Resuming stage 1 from step ${FROM_STEP}"
fi

eval "$(conda shell.bash hook)"
conda activate "${CONDA_ENV}"

# ─── Step registry for stage 1 ───────────────────────────────────────────────
STAGE1_STEPS=(
    "010 010_genotype.py"
    "020 020_genotype_validation.py"
    "030 030_bam_qc.py"
    "040 040_wasp_setup.py"
)

started=0
for entry in "${STAGE1_STEPS[@]}"; do
    id=$(echo "$entry" | awk '{print $1}')
    scr=$(echo "$entry" | awk '{print $2}')
    if [ -z "${FROM_STEP:-}" ] || [ "$id" = "${FROM_STEP}" ] || [ "$started" = "1" ]; then
        started=1
        echo ">>> $scr"
        python -u "$scr"
    else
        echo "--- skipping $scr (before FROM_STEP=${FROM_STEP})"
    fi
done

# Submit WASP jobs
WASP_DIR="./results/wasp"
atac_jobid=$(sbatch --parsable ${WASP_DIR}/WASP_atac.sh)
gex_jobid=$(sbatch --parsable ${WASP_DIR}/WASP_gex.sh)
echo "WASP submitted: ATAC=${atac_jobid}, GEX=${gex_jobid}"

# Chain stage 2 (FROM_STEP is not forwarded — stage 2 runs from its start)
stage2_jobid=$(sbatch --parsable \
  --dependency=afterok:${atac_jobid}:${gex_jobid} \
  -p ${STAGE2_PARTITION} -A ${STAGE2_ACCOUNT} -c ${STAGE2_CORES} \
  -t ${STAGE2_TIME} --mail-user=${SLURM_EMAIL} \
  run_stage2.sh)
echo "Stage 2 (${stage2_jobid}) chained after WASP"
echo "Stage 1 completed at: $(date)"
