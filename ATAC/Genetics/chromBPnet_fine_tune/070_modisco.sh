#!/bin/bash
#SBATCH -J 070_modisco
#SBATCH -p icelake-himem
#SBATCH -A YOUR_CPU_ACCOUNT
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 20
#SBATCH -t 12:00:00
#SBATCH -e logs/%x-%j.err
#SBATCH -o logs/%x-%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your-email@example.com

# ==============================================================================
# 070_modisco.sh — Average contribs across folds, then run TF-MoDISco
# ==============================================================================

set -euo pipefail
source config.sh

export CONTRIBS_DIR MODISCO_DIR

mkdir -p logs ${MODISCO_DIR}

eval "$(conda shell.bash hook)"
conda activate ${CONDA_ENV}

export LD_LIBRARY_PATH=${CONDA_PREFIX}/lib:${LD_LIBRARY_PATH:-}
export HDF5_PLUGIN_PATH=${CONDA_PREFIX}/lib/hdf5/plugin
export PYTHONUNBUFFERED=1

job_header

# --- Set up node-local scratch ---
LOCAL_DIR="/tmp/${SLURM_JOB_ID}/modisco"
mkdir -p ${LOCAL_DIR}
export TMPDIR=${LOCAL_DIR}/tmp
mkdir -p ${TMPDIR}

# Clean up local scratch on exit (success or failure)
cleanup() {
  echo "Cleaning up local scratch: ${LOCAL_DIR}"
  rm -rf "/tmp/${SLURM_JOB_ID}"
}
trap cleanup EXIT

echo "Local scratch:  ${LOCAL_DIR}"
echo "Modisco dir:    ${MODISCO_DIR}"
echo "Contribs dir:   ${CONTRIBS_DIR}"

# Export local dir so Python scripts can write there
export LOCAL_DIR

# ── Step 1: Average contribution scores across folds ──
# Check the RFS copy for idempotency; write to local scratch.
AVG_FILE_RFS="${MODISCO_DIR}/averaged_contribs.h5"
AVG_FILE_LOCAL="${LOCAL_DIR}/averaged_contribs.h5"

if [[ -f "${AVG_FILE_RFS}" ]]; then
  echo "Averaged contribs already exist at ${AVG_FILE_RFS}, copying to local scratch."
  cp "${AVG_FILE_RFS}" "${AVG_FILE_LOCAL}"
else
  echo "Averaging contribution scores across 5 folds..."

  python3 << 'PYEOF'
import hdf5plugin   # must come before h5py to register filters
import h5py
import numpy as np
import os

contribs_dir = os.environ["CONTRIBS_DIR"]
local_dir    = os.environ["LOCAL_DIR"]

folds = [f"{contribs_dir}/fold_{i}/peaks_shap.counts_scores.h5" for i in range(5)]
folds = [p for p in folds if os.path.exists(p)]
print(f"Found {len(folds)} folds")

# chrombpnet stores contributions as float16 to save disk space.
# numba (used by modisco-lite's pairwise_jaccard) does NOT support float16,
# so we must cast to float32 on load. Also avoids precision loss when averaging.
# chrombpnet stores as (N, 4, L); modisco wants (N, L, 4).
with h5py.File(folds[0], "r") as f:
    shap    = f["shap/seq"][:].astype(np.float32)
    one_hot = f["raw/seq"][:].astype(np.float32)

for p in folds[1:]:
    with h5py.File(p, "r") as f:
        shap += f["shap/seq"][:].astype(np.float32)
shap /= len(folds)

# Transpose to (N, L, 4)
shap    = shap.transpose(0, 2, 1)
one_hot = one_hot.transpose(0, 2, 1)
proj    = shap * one_hot

# Sanity check: numba will fail on anything other than float32/float64
assert shap.dtype == np.float32,    f"shap is {shap.dtype}, expected float32"
assert one_hot.dtype == np.float32, f"one_hot is {one_hot.dtype}, expected float32"

avg_path = f"{local_dir}/averaged_contribs.h5"
with h5py.File(avg_path, "w") as f:
    f.create_dataset("shap",    data=shap,    compression="gzip")
    f.create_dataset("one_hot", data=one_hot, compression="gzip")
    f.create_dataset("proj",    data=proj,    compression="gzip")

print(f"Saved: {avg_path}  shape={proj.shape}  dtype={shap.dtype}")
PYEOF

  # Copy averaged contribs to RFS so future re-runs can skip this step
  echo "Copying averaged contribs to ${AVG_FILE_RFS} ..."
  cp "${AVG_FILE_LOCAL}" "${AVG_FILE_RFS}"
fi

# ── Step 2: Run TF-MoDISco ──
# Write all outputs to local scratch, then rsync everything back at the end.
echo "Running TF-MoDISco..."

python3 << 'PYEOF'
import hdf5plugin   # must come before h5py
import h5py
import numpy as np
import os
import pickle
import traceback
import modiscolite
import modiscolite.tfmodisco
import modiscolite.io

local_dir = os.environ["LOCAL_DIR"]

# Read averaged contribs from local scratch (fast local I/O)
with h5py.File(f"{local_dir}/averaged_contribs.h5", "r") as f:
    shap    = f["shap"][:].astype(np.float32)
    one_hot = f["one_hot"][:].astype(np.float32)

print(f"Running MoDISco on {shap.shape[0]} sequences, L={shap.shape[1]}, dtype={shap.dtype}")

pos_patterns, neg_patterns = modiscolite.tfmodisco.TFMoDISco(
    hypothetical_contribs=shap,
    one_hot=one_hot,
    max_seqlets_per_metacluster=100000,
    sliding_window_size=20,
    flank_size=5,
    target_seqlet_fdr=0.05,
    n_leiden_runs=2,
    verbose=True,
)

# Safety net: pickle patterns BEFORE save_hdf5, so a save failure doesn't
# throw away the (expensive) MoDISco compute. If save_hdf5 crashes we can
# reload from the pickle and retry without rerunning MoDISco.
pkl_path = f"{local_dir}/modisco_patterns.pkl"
with open(pkl_path, "wb") as f:
    pickle.dump({"pos_patterns": pos_patterns, "neg_patterns": neg_patterns}, f)
print(f"Pickled patterns to: {pkl_path}")

# Save to HDF5 (the canonical output that the `modisco report` command reads).
# NOTE: recent modiscolite removed the `window_size` kwarg from save_hdf5 —
# the signature is now save_hdf5(filename, pos_patterns, neg_patterns).
out_path = f"{local_dir}/modisco_results.h5"
try:
    modiscolite.io.save_hdf5(out_path, pos_patterns, neg_patterns)
    print(f"Saved: {out_path}")
except Exception:
    print(f"save_hdf5 failed — patterns are preserved at {pkl_path}")
    traceback.print_exc()
    raise
PYEOF

# --- Copy results back to network filesystem ---
echo "Copying results to ${MODISCO_DIR} ..."
rsync -a --info=progress2 \
  "${LOCAL_DIR}/modisco_patterns.pkl" \
  "${LOCAL_DIR}/modisco_results.h5" \
  "${MODISCO_DIR}/"
echo "MoDISco outputs saved to: ${MODISCO_DIR}"

job_footer
