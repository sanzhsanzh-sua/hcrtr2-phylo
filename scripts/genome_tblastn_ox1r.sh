#!/bin/bash
# Полногеномный tblastn OX1R/OX2R (06_blast/queries_ox1r_region.fasta) для проверки отсутствия OX1R (2026-12-07):
# скат Amblyraja radiata GCF_010909765.2, угорь Anguilla anguilla GCF_013347855.1. Выход 06_blast/<вид>.og.tblastn.tsv
set -euo pipefail
cd "$HOME/projects/hcrtr2-phylo"; source "$HOME/miniforge3/etc/profile.d/conda.sh"; conda activate phylo
bash scripts/get_genomes.sh GCF_010909765.2:Amblyraja_radiata GCF_013347855.1:Anguilla_anguilla
for sp in Amblyraja_radiata Anguilla_anguilla; do
  fna=$(ls 00_raw/genomes/${sp}_*.fna)
  [ -e 06_blast/db/$sp.nsq ] || [ -e 06_blast/db/$sp.00.nsq ] || makeblastdb -in $fna -dbtype nucl -parse_seqids -out 06_blast/db/$sp > /dev/null
  tblastn -query 06_blast/queries_ox1r_region.fasta -db 06_blast/db/$sp -evalue 1e-5 -num_threads 24 -max_target_seqs 500 \
    -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen" > 06_blast/$sp.og.tblastn.tsv
  echo "$(date) $sp: $(wc -l < 06_blast/$sp.og.tblastn.tsv) HSP"
done
