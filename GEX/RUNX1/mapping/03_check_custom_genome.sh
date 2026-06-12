#!/bin/bash
CUSTOM_REF=./GRCh38_plus_transgenes

echo "=== 1. Directory structure ==="
echo "Expected: fasta/, genes/, star/ dirs with genome files and STAR index"
tree ${CUSTOM_REF}/

echo ""
echo "=== 2. Transgene contig in FASTA ==="
echo "Expected: RUNX1_OE_transgene as the last contig"
grep "^>" ${CUSTOM_REF}/fasta/genome.fa | tail -5

echo ""
echo "=== 3. Transgene genes in GTF ==="
echo "Expected: 6 lines — gene/transcript/exon for RUNX1-transgene and mCherry"
zgrep "RUNX1-transgene\|mCherry" ${CUSTOM_REF}/genes/genes.gtf.gz

echo ""
echo "=== 4. Transgene in STAR index ==="
echo "Expected: RUNX1_OE_transgene with length 4179"
grep "RUNX1_OE_transgene" ${CUSTOM_REF}/star/chrNameLength.txt

echo ""
echo "=== 5. Reference metadata ==="
echo "Expected: mkref_version cellranger-9.0.1, genome GRCh38_plus_transgenes"
cat ${CUSTOM_REF}/reference.json

echo ""
echo "=== All checks complete ==="