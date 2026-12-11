#!/usr/bin/env bash
set -euo pipefail

mkdir -p data/raw_data results/fastqc

while IFS= read -r SRR; do
  [[ -z "$SRR" ]] && continue
  echo "=== Downloading 2M read pairs for $SRR ==="
  fastq-dump \
    --split-files \
    --gzip \
    -X 2000000 \
    --outdir data/raw_data \
    "$SRR"
done < data/srr_list.txt

echo "=== Running FastQC ==="
fastqc data/raw_data/*.fastq.gz --outdir results/fastqc

echo "=== Running MultiQC ==="
multiqc results/fastqc --outdir results/fastqc --force
