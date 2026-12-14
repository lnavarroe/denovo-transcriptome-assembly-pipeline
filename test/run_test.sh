#!/usr/bin/env bash
# Quick end-to-end test: simulate reads, then run the full pipeline on them.
# Takes about 15-20 minutes on 2 CPU cores. BUSCO is skipped so no lineage
# download is needed.
#
#   mamba activate transcriptome_assembly
#   bash test/run_test.sh [THREADS]
#
# Expected result: about 300 genes in test_output/final_transcriptome.main_isoforms.fasta
# and a report at test_output/assembly_report.html
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
THREADS="${1:-2}"
DATA="${HERE}/test_data"
OUT="${HERE}/test_output"

python3 "${HERE}/simulate_reads.py" "$DATA"

bash "${HERE}/../denovo_transcriptome_pipeline.sh" \
    --r1-rep1 "${DATA}/rep1_R1.fastq.gz" --r2-rep1 "${DATA}/rep1_R2.fastq.gz" \
    --r1-rep2 "${DATA}/rep2_R1.fastq.gz" --r2-rep2 "${DATA}/rep2_R2.fastq.gz" \
    --r1-rep3 "${DATA}/rep3_R1.fastq.gz" --r2-rep3 "${DATA}/rep3_R2.fastq.gz" \
    --strand RF --lineage skip --species Test_species \
    --outdir "$OUT" --threads "$THREADS" --memory 4

N=$(grep -c '^>' "${OUT}/final_transcriptome.main_isoforms.fasta")
echo ""
echo "TEST FINISHED: ${N} genes assembled from 300 simulated genes."
echo "Open ${OUT}/assembly_report.html in a browser."
