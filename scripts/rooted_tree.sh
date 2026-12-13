#!/bin/bash
set -euo pipefail
cd "$HOME/projects/hcrtr2-phylo"

echo "=== выравнивание ==="
mafft --maxiterate 1000 --localpair --thread 8 \
  01_clean/set_with_outgroup.fasta > 02_align/rooted.aln.fasta

echo "=== обрезка ==="
trimal -in 02_align/rooted.aln.fasta -out 03_trim/rooted.trim.fasta -automated1

OG=$(grep '^>' 03_trim/rooted.trim.fasta | grep NPFFR | sed 's/^>//' | awk '{print $1}' | paste -sd, -)
echo "аутгруппа: $OG"

echo "=== дерево ==="
iqtree -s 03_trim/rooted.trim.fasta -m MFP --mset LG,WAG,JTT,VT \
  -B 1000 --alrt 1000 -T 4 --prefix 04_tree/rooted -o "$OG" --redo
