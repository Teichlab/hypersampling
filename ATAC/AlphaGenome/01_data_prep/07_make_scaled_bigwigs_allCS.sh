#!/bin/bash
# Per cell-state ATAC + RNA (+/-) scaling for allCS pipeline.
# ATAC -> 100M CPM, RNA(+/-) jointly -> 100M RPM (combined).
# Reads bedGraph from bigwigs_lvl4_5Apr26/, writes scaled bedGraph + bigWig to bigwigs_allCS_scaled/.

set -euo pipefail

cell_type="${1:?usage: $0 <cell_state>}"

src_dir="/path/to/data/project/hypersampling/alphagenome/bigwigs_lvl4_5Apr26"
dst_dir="/path/to/data/project/hypersampling/alphagenome/heart_ag/bigwigs_allCS_scaled"
genome="/path/to/data/resources/ucsc_genomes/hg38.chrom.sizes"
b2bw="/path/to/data/scripts/binaries/bedGraphToBigWig"
target_cpm=100000000

mkdir -p "$dst_dir"

atac_in="${src_dir}/atac_HS.${cell_type}.bedGraph"
gp_in="${src_dir}/gex_plus_HS.${cell_type}.bedGraph"
gm_in="${src_dir}/gex_minus_HS.${cell_type}.bedGraph"

for f in "$atac_in" "$gp_in" "$gm_in"; do
    [[ -s "$f" ]] || { echo "MISSING $f" >&2; exit 1; }
done

atac_out_bw="${dst_dir}/atac_HS.${cell_type}.bw"
gp_out_bw="${dst_dir}/gex_plus_HS.${cell_type}.bw"
gm_out_bw="${dst_dir}/gex_minus_HS.${cell_type}.bw"

# Idempotent skip if all three outputs already present and non-empty
if [[ -s "$atac_out_bw" && -s "$gp_out_bw" && -s "$gm_out_bw" ]]; then
    echo "[$(date +%H:%M:%S)] SKIP $cell_type (outputs exist)"
    exit 0
fi

echo "[$(date +%H:%M:%S)] Scaling ATAC for $cell_type..."
atac_sf=$(awk -v target="$target_cpm" '{sum += $4 * ($3 - $2)} END {if (sum>0) printf "%.10f\n", target / sum; else exit 1}' "$atac_in")
awk -v sf="$atac_sf" 'BEGIN {OFS="\t"} {$4 = sprintf("%.4f", $4 * sf); print $0}' "$atac_in" \
  | LC_COLLATE=C sort -T "$dst_dir" -S 16G --parallel=4 -k1,1 -k2,2n > "${dst_dir}/atac_HS.${cell_type}.scaled.bedGraph"
"$b2bw" "${dst_dir}/atac_HS.${cell_type}.scaled.bedGraph" "$genome" "$atac_out_bw"

echo "[$(date +%H:%M:%S)] Scaling RNA for $cell_type..."
rna_sf=$(awk -v target="$target_cpm" '{sum += $4 * ($3 - $2)} END {if (sum>0) printf "%.10f\n", target / sum; else exit 1}' "$gp_in" "$gm_in")
for f in "$gp_in" "$gm_in"; do
    base=$(basename "$f" .bedGraph)
    awk -v sf="$rna_sf" 'BEGIN {OFS="\t"} {$4 = sprintf("%.4f", $4 * sf); print $0}' "$f" \
      | LC_COLLATE=C sort -T "$dst_dir" -S 16G --parallel=4 -k1,1 -k2,2n > "${dst_dir}/${base}.scaled.bedGraph"
    "$b2bw" "${dst_dir}/${base}.scaled.bedGraph" "$genome" "${dst_dir}/${base}.bw"
done

# Clean intermediate scaled.bedGraph (saves ~600MB per state)
rm -f "${dst_dir}/atac_HS.${cell_type}.scaled.bedGraph" \
      "${dst_dir}/gex_plus_HS.${cell_type}.scaled.bedGraph" \
      "${dst_dir}/gex_minus_HS.${cell_type}.scaled.bedGraph"

echo "[$(date +%H:%M:%S)] Done $cell_type (atac_sf=$atac_sf rna_sf=$rna_sf)"
