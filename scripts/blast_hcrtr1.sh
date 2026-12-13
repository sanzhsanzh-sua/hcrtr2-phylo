#!/bin/bash
# tblastn белков OX1R/OX2R (06_blast/queries.fasta) по геномам курицы, данио, Xenopus (00_raw/genomes, scripts/get_genomes.sh).
# Выход: 06_blast/<вид>.tblastn.tsv (outfmt 6 + длины, e<=1e-5). 2026-12-01.
set -euo pipefail
cd "$HOME/projects/hcrtr2-phylo"
source "$HOME/miniforge3/etc/profile.d/conda.sh"; conda activate phylo
mkdir -p 06_blast/db
for sp in ${*:-Gallus_gallus Danio_rerio Xenopus_tropicalis}; do
  until ls 00_raw/genomes/${sp}_*.fna >/dev/null 2>&1 && ! [ -e 00_raw/genomes/$sp.zip ]; do sleep 30; done
  fna=$(ls 00_raw/genomes/${sp}_*.fna)
  [ -e 06_blast/db/$sp.nsq ] || [ -e 06_blast/db/$sp.00.nsq ] || makeblastdb -in $fna -dbtype nucl -parse_seqids -out 06_blast/db/$sp > /dev/null
  echo "$(date) tblastn $sp"
  tblastn -query 06_blast/queries.fasta -db 06_blast/db/$sp -evalue 1e-5 -num_threads 24 -max_target_seqs 500 \
    -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen" > 06_blast/$sp.tblastn.tsv
  echo "$(date) $sp: $(wc -l < 06_blast/$sp.tblastn.tsv) HSP"
done
echo "=== tblastn готово ==="
