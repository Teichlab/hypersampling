# ChromBPNet pipeline

Train a ChromBPNet model on pseudobulk ATAC-seq from a single cell type to
discover which TF motifs drive (or reduce) chromatin accessibility.

## Directory structure

```
results/
├── shared/
│   └── bias_model_<BIAS_CELL_TYPE>/   ← trained once, reused across cell types
└── <cell_type_key>/
    └── <cell_type>/
        ├── <cell_type>__sorted.tsv
        ├── peaks/
        ├── splits/
        ├── negatives/
        ├── models/fold_{0..4}/
        ├── contribs/fold_{0..4}/
        └── modisco/
            └── report/

logs/
├── dispatch_*.log               ← dispatch_multi.sh job submission logs
└── *.out, *.err                 ← per-step SLURM logs
```

## Pipeline

```
Phase 1 — Bias model (once only, uses deepest cell type):
  010 --bias  ← Extract fragments for bias cell type        (~3 hrs, CPU)
  020 --bias  ← Call peaks for bias cell type                (~5 min, CPU)
  030 --bias  ← Chr splits + negatives for bias cell type    (~1 hr, CPU)
  040         ← Train Tn5 bias model                         (~2-4 hrs, GPU)

Phase 2 — Target cell type:
  010         ← Extract fragments                            (~3 hrs, CPU)
  020         ← Call peaks (MACS2)                           (~5 min, CPU)
  030         ← Chr splits + GC-matched negatives            (~1 hr, CPU)
  050 [0..4]  ← Train 5-fold ChromBPNet models               (~4 hrs each, GPU)
  060 [0..4]  ← DeepSHAP contribution scores                 (~12 hrs each, GPU)
  070         ← Average contribs + TF-MoDISco                (~2-4 hrs, CPU)
  080         ← MoDISco report (TOMTOM vs JASPAR)             (~5 min, CPU)
```

## Configuration

`config.sh` defines all paths and parameters. The four cell-type variables
accept environment variable overrides, so the same config file works for both
single-cell-type and multi-cell-type dispatch:

```bash
# These are defaults — overridden by env vars when using dispatch_multi.sh
CELL_TYPE="${CELL_TYPE:-VentricularCardiomyocytes}"
CELL_TYPE_KEY="${CELL_TYPE_KEY:-cell_type_12Nov2024}"
BIAS_CELL_TYPE="${BIAS_CELL_TYPE:-VentricularCardiomyocytes}"
BIAS_CELL_TYPE_KEY="${BIAS_CELL_TYPE_KEY:-cell_type_12Nov2024}"
```

All paths are derived automatically from these four variables.

## Setup

```bash
# 1. Create conda env
bash 000_make_conda_env.sh

# 2. Create logs dir
mkdir -p logs
```

## Usage: single cell type

```bash
# Full pipeline from scratch (preps bias cell type + target cell type)
bash run_pipeline.sh

# Skip bias prep (bias model already trained)
bash run_pipeline.sh --skip-bias

# Resume from a specific step
bash run_pipeline.sh --skip-bias --from 050

# Chain after an external job
bash run_pipeline.sh --skip-bias --after 12345
```

## Usage: multiple cell types in parallel

For running many cell types at once, use `dispatch_multi.sh` with a manifest
file (`cell_types.tsv`). Cell types sharing the same bias model are grouped
automatically — the bias pipeline runs once per group, and all dependent cell
types wait for it before starting training.

### 1. Edit `cell_types.tsv`

Tab-separated, one row per cell type. Lines starting with `#` are ignored.

```tsv
# CELL_TYPE	CELL_TYPE_KEY	BIAS_CELL_TYPE	BIAS_CELL_TYPE_KEY
VentricularCardiomyocytes	cell_type_12Nov2024	VentricularCardiomyocytes	cell_type_12Nov2024
SmoothMuscleCellsCoronaryArtery	cell_state_12Nov2024	VentricularCardiomyocytes	cell_type_12Nov2024
Fibroblasts	cell_type_12Nov2024	VentricularCardiomyocytes	cell_type_12Nov2024
Macrophages	cell_type_12Nov2024	VentricularCardiomyocytes	cell_type_12Nov2024
```

### 2. Dispatch

```bash
# Submit all cell types
bash dispatch_multi.sh

# Preview what would be submitted (no jobs created)
bash dispatch_multi.sh --dry-run

# Use a different manifest
bash dispatch_multi.sh --file batch2.tsv

# Resume all cell types from a specific step
bash dispatch_multi.sh --from 060
```

All output is logged to `logs/dispatch_<timestamp>.log` for looking up job IDs
later.

### How bias model coordination works

`dispatch_multi.sh` groups cell types by their `BIAS_CELL_TYPE` column. For
each unique bias cell type it checks whether `bias.h5` already exists on disk.
If so, it skips bias training entirely and all cell types in that group start
immediately. If not, it submits the bias pipeline (010–040) once, and every
cell type in the group receives `--after <bias_job_id>` so their pipelines
wait for the bias model via SLURM's `afterok` dependency.

Each individual step script (010–080) also has its own idempotency check — if
its output file already exists, it prints a message and exits. This means
resubmitting the same manifest is safe: completed steps are skipped
automatically.

### How parallelism works

Within each cell type, steps 010→020→030 run sequentially. Step 050 fans out
into 5 parallel GPU jobs (one per fold). Step 060 similarly fans out into 5
parallel GPU jobs, each waiting for all 050 folds to complete. Steps 070 and
080 wait for all 060 folds.

Across cell types, all pipelines run independently and in parallel. A 5-second
delay between submissions avoids overloading the SLURM scheduler.

## Running on a different cell type (single)

For a quick one-off run, you can still use `run_pipeline.sh` directly by
setting environment variables:

```bash
CELL_TYPE=Fibroblasts CELL_TYPE_KEY=cell_type_12Nov2024 \
  bash run_pipeline.sh --skip-bias
```

Or edit the defaults in `config.sh` and run `bash run_pipeline.sh --skip-bias`.
The bias model is reused automatically.

## Outputs

- `results/shared/bias_model_*/models/bias.h5` — Tn5 bias model
- `results/<key>/<cell_type>/models/fold_*/models/chrombpnet_nobias.h5` — trained models
- `results/<key>/<cell_type>/contribs/fold_*/peaks_shap.*` — contribution scores
- `results/<key>/<cell_type>/modisco/modisco_results.h5` — de novo motifs
- `results/<key>/<cell_type>/modisco/report/` — HTML report with TOMTOM matches to JASPAR
- `results/<key>/<cell_type>/configs/<date>.config.sh` — snapshot of config used for each run

## Interpreting results

After MoDISco, examine the discovered motifs:
- **Positive motifs** = drive accessibility (likely activators: AP-1, NF-κB, BACH?)
- **Negative motifs** = reduce accessibility (potential repressors: RUNX1?)
- Compare with motifmatchr results from notebook 020_enrichment_analysis

## Total compute (per cell type)

- GPU time: ~30 hours (bias + 5 folds training + 5 folds contribs)
- CPU time: ~10 hours (fragments, peaks, negatives, modisco)
- Memory: 64 GB for fragments, 60 GB for training, 120 GB for MoDISco

## Files

```
config.sh                       ← All paths and parameters (env-var overridable)
cell_types.tsv                  ← Manifest for multi-cell-type dispatch
dispatch_multi.sh               ← Submit pipelines for all cell types in manifest
run_pipeline.sh                 ← Submit pipeline for one cell type (SLURM deps)
010_make_fragments.sh / .R      ← Extract fragments from ArchR (ArchR env)
020_call_peaks.sh               ← MACS2 peak calling (chrombpnet env)
030_prep_inputs.sh              ← Chr splits + negatives (chrombpnet env)
040_train_bias_model.sh         ← Bias model training (chrombpnet env, GPU)
050_train_chrombpnet.sh         ← ChromBPNet training (chrombpnet env, GPU)
060_get_contribs.sh             ← DeepSHAP scores (chrombpnet env, GPU)
070_modisco.sh                  ← MoDISco motif discovery (chrombpnet env, CPU)
080_modisco_report.sh           ← TOMTOM report vs JASPAR (chrombpnet env, CPU)
```
