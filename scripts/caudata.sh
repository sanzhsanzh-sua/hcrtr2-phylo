#!/bin/bash
set -euo pipefail
cd "$HOME/projects/hcrtr2-phylo"

esearch -db protein -query 'HCRTR1[Gene Name] AND Vertebrata[Organism] NOT Mammalia[Organism] AND refseq[filter]' | efetch -format fasta > 00_raw/caudata_ox1r.fasta
echo "скачано: $(grep -c '^>' 00_raw/caudata_ox1r.fasta)"

awk '/^>/{
  hdr=$0
  match(hdr, /\[[^][]*\]$/); sp=substr(hdr,RSTART+1,RLENGTH-2); gsub(/ /,"_",sp)
  print ">" sp "_OX1Rpred"; next
} {print}' 00_raw/caudata_ox1r.fasta > 01_clean/caudata_renamed.fasta

cat 01_clean/set_clean.fasta 01_clean/caudata_renamed.fasta | seqkit rmdup -n > 01_clean/set_caudata.fasta
seqkit stats 01_clean/set_caudata.fasta

mafft --maxiterate 1000 --localpair --thread 8 01_clean/set_caudata.fasta > 02_align/caudata.aln.fasta
trimal -in 02_align/caudata.aln.fasta -out 03_trim/caudata.trim.fasta -automated1
iqtree -s 03_trim/caudata.trim.fasta -m MFP --mset LG,WAG,JTT,VT -B 1000 --alrt 1000 -T 4 --prefix 04_tree/caudata --redo

echo "=== готово ==="
