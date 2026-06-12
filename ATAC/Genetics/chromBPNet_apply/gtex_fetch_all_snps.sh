mkdir -p logs

cut -d',' -f17 ./data/snps/snps.csv \
  | tail -n +2 \
  | sed 's/:/_/g' \
  | sort -u \
  > ./data/snps/gtex_variants_unique.txt

python ./gtex_fetch.py \
  --variants @./data/snps/gtex_variants_unique.txt \
  --tissues UBERON:0006631 UBERON:0006566 UBERON:0001621 \
  --outdir ./results/gtex \
  --dataset-id gtex_v10 \
  2>&1 | tee logs/gtex_fetch_all_unique_snps.log