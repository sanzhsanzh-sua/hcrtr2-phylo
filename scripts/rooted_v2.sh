#!/bin/bash
# Укоренённое дерево v2 (2026-11-29): исправленный noOXR (кошка X1, лошадь X4,
# Xenopus без а.к. 1-16) + NPFFR1/2 человека и мыши как внешняя группа.
# Параметры те же, что в rooted_tree.sh; старые файлы rooted.* не перезаписываются.
set -euo pipefail
cd "$HOME/projects/hcrtr2-phylo"
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda activate phylo

echo "=== набор ==="
[ -f 01_clean/set_with_outgroup.before_fix.fasta ] || \
  cp -p 01_clean/set_with_outgroup.fasta 01_clean/set_with_outgroup.before_fix.fasta
{ cat 01_clean/noOXR.fasta
  seqkit grep -r -n -p NPFFR 01_clean/set_with_outgroup.before_fix.fasta
} > 01_clean/set_with_outgroup.fasta
seqkit stats 01_clean/set_with_outgroup.fasta

echo "=== выравнивание (MAFFT L-INS-i) ==="
mafft --maxiterate 1000 --localpair --thread 8 \
  01_clean/set_with_outgroup.fasta > 02_align/rooted_v2.aln.fasta

echo "=== обрезка (trimAl -automated1) ==="
trimal -in 02_align/rooted_v2.aln.fasta -out 03_trim/rooted_v2.trim.fasta -automated1

OG=$(grep '^>' 03_trim/rooted_v2.trim.fasta | grep NPFFR | sed 's/^>//' | awk '{print $1}' | paste -sd, -)
echo "аутгруппа: $OG"

echo "=== дерево (IQ-TREE) ==="
iqtree -s 03_trim/rooted_v2.trim.fasta -m MFP --mset LG,WAG,JTT,VT \
  -B 1000 --alrt 1000 -T 8 --seed 12345 --prefix 04_tree/rooted_v2 -o "$OG" --redo
