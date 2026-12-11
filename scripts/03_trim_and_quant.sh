#!/usr/bin/env bash
set -euo pipefail

mkdir -p data/trimmed results/quants

while IFS= read -r SRR; do
  [[ -z "$SRR" ]] && continue

  if [[ -d "results/quants/${SRR}" ]]; then
    echo "=== Skipping $SRR (already quantified) ==="
    continue
  fi

  echo "=== Trimming paired-end reads for $SRR ==="
  trim_galore \
    --paired \
    --quality 20 \
    --fastqc \
    --cores 4 \
    --output_dir data/trimmed \
    "data/raw_data/${SRR}_1.fastq.gz" \
    "data/raw_data/${SRR}_2.fastq.gz"

  echo "=== Quantifying $SRR with Salmon ==="
  salmon quant \
    -i reference/human_grch38_index \
    -l A \
    -1 "data/trimmed/${SRR}_1_val_1.fq.gz" \
    -2 "data/trimmed/${SRR}_2_val_2.fq.gz" \
    --validateMappings \
    -p 4 \
    -o "results/quants/${SRR}"
done < data/srr_list.txt

echo "=== Updating MultiQC Report ==="
multiqc results/fastqc data/trimmed results/quants --outdir results/fastqc --force
