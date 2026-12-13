#!/bin/bash
# Скачивание референсных геномов NCBI (Datasets API v2) для tblastn-поиска HCRTR1, 2026-12-01.
set -euo pipefail
cd "$HOME/projects/hcrtr2-phylo/00_raw/genomes"
# аргументы: ACC:Вид ...; по умолчанию — первые три генома. Хрящевые (синтения): GCF_902713615.2:Scyliorhinus_canicula GCF_018977255.1:Callorhinchus_milii
LIST=${*:-GCF_016699485.2:Gallus_gallus GCF_052040795.2:Danio_rerio GCF_000004195.4:Xenopus_tropicalis}
for a in $LIST; do
  acc=${a%%:*}; sp=${a##*:}
  [ -s ${sp}_${acc}.fna ] && { echo "$sp уже есть"; continue; }
  echo "$(date) $sp $acc: скачиваю"
  curl -s --retry 5 -o $sp.zip "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/$acc/download?include_annotation_type=GENOME_FASTA&include_annotation_type=GENOME_GFF"
  mkdir -p tmp_$sp && unzip -q -o $sp.zip -d tmp_$sp
  cat tmp_$sp/ncbi_dataset/data/$acc/*.fna > ${sp}_${acc}.fna
  mv tmp_$sp/ncbi_dataset/data/$acc/genomic.gff ${sp}_${acc}.gff
  rm -rf tmp_$sp $sp.zip
  echo "$(date) $sp: $(grep -c '>' ${sp}_${acc}.fna) последовательностей, $(du -h ${sp}_${acc}.fna | cut -f1)"
done
echo "=== геномы готовы ==="
