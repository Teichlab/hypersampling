#!/bin/bash
#SBATCH -J scG_stage2
#SBATCH -e ./logs/stage2.%A.e
#SBATCH -o ./logs/stage2.%A.o
#SBATCH --mail-type=ALL

# Load Rocky Linux 8
. /etc/profile.d/modules.sh                # Leave this line (enables the module command)
module purge                               # Removes all modules still loaded
module load rhel8/default-icl              # REQUIRED - loads the basic environment

export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

set -eo pipefail
source config.sh
echo "Stage 2 started at: $(date)"
if [ -n "${FROM_STEP:-}" ]; then
    echo "Resuming stage 2 from step ${FROM_STEP}"
fi

eval "$(conda shell.bash hook)"
conda activate "${CONDA_ENV}"

# ─── Step registry for stage 2 ───────────────────────────────────────────────
STAGE2_STEPS=(
    "050 050_postwasp_qc.py"
    "060 060_allele_count.py"
    "070 070_pseudobulk.py"
    "080 080_ase.py"
    "090 090_caqtl.py"
    "100 100_eqtl.py"
    "110 report_AS.py"
    "120 report_QTL.py"
)

started=0
for entry in "${STAGE2_STEPS[@]}"; do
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

echo "Stage 2 completed at: $(date)"
