#!/bin/bash
set -euo pipefail
cd "$HOME/projects/hcrtr2-phylo"

cat > 01_clean/taxa.txt <<'TAXA'
Homo sapiens
Pan troglodytes
Mus musculus
Rattus norvegicus
Canis lupus familiaris
Felis catus
Bos taurus
Sus scrofa
Equus caballus
Loxodonta africana
Monodelphis domestica
Ornithorhynchus anatinus
Gallus gallus
Taeniopygia guttata
Anolis carolinensis
Chrysemys picta
Xenopus tropicalis
Danio rerio
Oryzias latipes
Takifugu rubripes
Latimeria chalumnae
TAXA

grep '^>' 01_clean/one_per_species.fasta \
  | grep -F -f 01_clean/taxa.txt \
  | sed 's/^>//' | awk '{print $1}' > 01_clean/final_ids.txt
echo "отобрано записей: $(wc -l < 01_clean/final_ids.txt)"

seqkit grep -f 01_clean/final_ids.txt 01_clean/one_per_species.fasta \
  > 01_clean/final_set.fasta

# короткие читаемые имена вида Homo_sapiens_OX2R
awk '/^>/{
  hdr=$0
  match(hdr, /\[[^][]*\]$/); sp=substr(hdr,RSTART+1,RLENGTH-2); gsub(/ /,"_",sp)
  t=(hdr ~ /type 1/)?"OX1R":(hdr ~ /type 2/)?"OX2R":"OXR"
  print ">" sp "_" t; next
} {print}' 01_clean/final_set.fasta > 01_clean/final_renamed.fasta

seqkit stats 01_clean/final_renamed.fasta
grep '^>' 01_clean/final_renamed.fasta | sort
