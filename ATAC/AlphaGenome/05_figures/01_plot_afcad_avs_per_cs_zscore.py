"""Phase-5 Fig 1 — AF / CAD / AVS per-cell-state z-score scatter, EQUAL axes (v4, FINAL).

Replaces the earlier raw-score AF-vs-CAD scatter (old 01) and the older 3-disease
z-score scatter (old 02). Per-disease within-disease z-score of |effect|, ATAC-z (x)
vs RNA-z (y) on one identical square axis range so the two modalities are directly
comparable; cardiomyocyte / myeloid / endothelial states annotated per disease.

Origin: ag1/local_inference_env/user_AVS_linprob100K/plot_3disease_per_cs_scatter_eqaxes.py
(2026-06-10, "ZSCORE_eqaxes_v4"). Vendored here with bundle-relative paths.

Inputs (bundle data, submission/data/derived/):
  - atac_vs_rna_per_disease_per_cs.tsv   (AF + CAD per-CS atac_raw / rna_raw)
  - merged_atac_8snp.csv, merged_rna_max_per_cs.csv  (AVS 8-variant per-CS)
Outputs (submission/figures/):
  - scatter_per_cs_ZSCORE_eqaxes_v4_{AF,CAD,AVS}.{png,pdf}

Run from anywhere:  python 01_plot_afcad_avs_per_cs_zscore_eqaxes_v4.py
"""
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from adjustText import adjust_text

# submission/ root resolved from this file: 05_figures -> final_submission_notebook -> submission
SUB = Path(__file__).resolve().parents[2]
DATA = SUB / "data" / "derived"
FIG_OUT = SUB / "figures"
FIG_OUT.mkdir(exist_ok=True)

AFCAD_TBL = DATA / "atac_vs_rna_per_disease_per_cs.tsv"

CT_PALETTE = {
    'Adipocytes':                '#1f77b4',
    'AtrialCardiomyocytes':      '#ff7f0e',
    'CardiacConductionSystem':   '#279e68',
    'EndocardialCells':          '#d62728',
    'EndothelialCells':          '#aa40fc',
    'EpicardialCells':           '#8c564b',
    'Fibroblasts':               '#e377c2',
    'LymphaticEndothelialCells': '#b5bd61',
    'LymphoidCellsB':            '#17becf',
    'LymphoidCellsNonB':         '#aec7e8',
    'MastCells':                 '#ffbb78',
    'MyeloidCells':              '#98df8a',
    'NerveFibroblasts':          '#ff9896',
    'NeuralCells':                '#c5b0d5',
    'Pericytes':                  '#c49c94',
    'SmoothMuscleCells':          '#f7b6d2',
    'ValveFibroblasts':           '#dbdb8d',
    'VentricularCardiomyocytes':  '#9edae5',
}
CT_ORDER = list(CT_PALETTE.keys())

afcad = pd.read_csv(AFCAD_TBL, sep='\t', index_col=0).reset_index().rename(columns={'index': 'disease'})
cs_to_ct = afcad.drop_duplicates('cell_state').set_index('cell_state')['cell_type'].to_dict()
print(f'CS->CT map: {len(cs_to_ct)} cell states')

af = afcad[afcad.disease == 'AF'][['cell_state', 'atac_raw', 'rna_raw', 'cell_type']].copy()
cad = afcad[afcad.disease == 'CAD'][['cell_state', 'atac_raw', 'rna_raw', 'cell_type']].copy()

atac = pd.read_csv(DATA / 'merged_atac_8snp.csv')
rna_max = pd.read_csv(DATA / 'merged_rna_max_per_cs.csv')
atac['abs_atac'] = atac.atac.abs()
rna_max['abs_rna'] = rna_max.rna_top.abs()
avs = pd.merge(
    atac.groupby('cell_state')['abs_atac'].mean().reset_index(name='atac_raw'),
    rna_max.groupby('cell_state')['abs_rna'].mean().reset_index(name='rna_raw'),
    on='cell_state',
)
avs['cell_type'] = avs.cell_state.map(cs_to_ct)
missing = avs[avs.cell_type.isna()].cell_state.tolist()
if missing:
    print(f'WARN: AVS cs with no CT mapping: {missing}')

CM_CTS = {'AtrialCardiomyocytes', 'CardiacConductionSystem'}
MYELOID_CTS = {'MyeloidCells'}
EC_CTS = {'EndothelialCells'}

# z-score within disease
for d in (af, cad, avs):
    d['atac_z'] = (d['atac_raw'] - d['atac_raw'].mean()) / d['atac_raw'].std()
    d['rna_z'] = (d['rna_raw'] - d['rna_raw'].mean()) / d['rna_raw'].std()

datasets = [
    ('AF (n=435 variants)', af, CM_CTS),
    ('CAD (n=208 variants)', cad, MYELOID_CTS),
    ('AVS (n=8 variants)', avs, EC_CTS),
]

ANNOT_FONTSIZE = 8.5


def equal_lims(x_col, y_col):
    """One symmetric range covering BOTH x and y across all datasets."""
    lo = min(min(d[x_col].min(), d[y_col].min()) for _, d, _ in datasets)
    hi = max(max(d[x_col].max(), d[y_col].max()) for _, d, _ in datasets)
    pad = 0.05 * (hi - lo)
    return (lo - pad, hi + pad)


def make_single_scatter(df, label_cts, x_col, y_col, xlabel, ylabel, lim, out_basename):
    fig, ax = plt.subplots(figsize=(6.8, 6.8))
    for ct in CT_ORDER:
        sub = df[df.cell_type == ct]
        if sub.empty:
            continue
        ax.scatter(sub[x_col], sub[y_col],
                   s=70, c=CT_PALETTE[ct], edgecolor='black', linewidth=0.5,
                   alpha=0.92, label=ct, zorder=3)
    label_set = df[df.cell_type.isin(label_cts)]
    texts = []
    for _, row in label_set.iterrows():
        texts.append(ax.text(row[x_col], row[y_col], row.cell_state,
                             fontsize=ANNOT_FONTSIZE, alpha=0.95, zorder=4,
                             fontweight='medium'))
    if texts:
        adjust_text(texts, ax=ax,
                    arrowprops=dict(arrowstyle='-', color='gray', lw=0.5, alpha=0.8),
                    expand_points=(2.8, 3.0), expand_text=(2.6, 2.8),
                    force_text=(1.6, 1.9), force_points=(1.2, 1.4),
                    lim=1500, only_move={'points': 'xy', 'text': 'xy'})
    ax.set_xlabel(xlabel, fontsize=14)
    ax.set_ylabel(ylabel, fontsize=14)
    ax.tick_params(axis='both', labelsize=12)
    ax.grid(alpha=0.3, lw=0.3)
    # identical scale on both axes + square box
    ax.set_xlim(*lim)
    ax.set_ylim(*lim)
    ax.set_aspect('equal', adjustable='box')
    ax.axhline(0, color='gray', ls=':', lw=0.6, zorder=0)
    ax.axvline(0, color='gray', ls=':', lw=0.6, zorder=0)
    ax.plot(lim, lim, color='gray', ls='--', lw=0.6, zorder=0)  # x=y diagonal

    handles = [Line2D([0], [0], marker='o', color='w', label=ct,
                       markerfacecolor=CT_PALETTE[ct],
                       markeredgecolor='black', markeredgewidth=0.5, markersize=9)
               for ct in CT_ORDER]
    fig.legend(handles=handles, loc='upper center', ncol=6, fontsize=10,
               bbox_to_anchor=(0.5, 1.02), frameon=False)
    plt.tight_layout(rect=[0, 0, 1, 0.90])

    out_pdf = FIG_OUT / f'{out_basename}.pdf'
    out_png = FIG_OUT / f'{out_basename}.png'
    plt.savefig(out_pdf, bbox_inches='tight')
    plt.savefig(out_png, dpi=200, bbox_inches='tight')
    plt.close()
    print(f'Saved: {out_png}')


lim = equal_lims('atac_z', 'rna_z')
print(f'shared equal axis range: {lim}')
for title, df, label_cts in datasets:
    tag = title.split(' ')[0]
    make_single_scatter(
        df, label_cts, 'atac_z', 'rna_z',
        'ATAC z-score (within-disease normalized)',
        'RNA z-score (within-disease normalized)',
        lim, f'scatter_per_cs_ZSCORE_eqaxes_v4_{tag}')
