#!/bin/bash
set -euo pipefail
cd "$HOME/projects/hcrtr2-phylo"

seqkit grep -v -n -p Danio_rerio_OXR 01_clean/final_renamed.fasta > 01_clean/set_clean.fasta
echo "после чистки: $(grep -c '^>' 01_clean/set_clean.fasta)"

: > 00_raw/outgroup_npffr.fasta
for sp in "Homo sapiens" "Mus musculus"; do
  for g in NPFFR1 NPFFR2; do
    esearch -db protein -query "$g[Gene Name] AND \"$sp\"[Organism] AND refseq[filter]" \
      | efetch -format fasta >> 00_raw/outgroup_npffr.fasta
  done
done

awk '/^>/{
  hdr=$0
  match(hdr, /\[[^][]*\]$/); sp=substr(hdr,RSTART+1,RLENGTH-2); gsub(/ /,"_",sp)
  g = (hdr ~ /receptor 1/) ? "NPFFR1" : (hdr ~ /receptor 2/) ? "NPFFR2" : "NPFFR"
  print ">" sp "_" g; next
} {print}' 00_raw/outgroup_npffr.fasta > 01_clean/outgroup_tmp.fasta

cat 01_clean/set_clean.fasta 01_clean/outgroup_tmp.fasta | seqkit rmdup -n > 01_clean/set_with_outgroup.fasta

echo "итого в наборе: $(grep -c '^>' 01_clean/set_with_outgroup.fasta)"
echo "--- внешняя группа ---"
grep '^>' 01_clean/set_with_outgroup.fasta | grep NPFFR
