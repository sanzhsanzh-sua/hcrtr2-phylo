#!/bin/bash
# Пересборка основного набора noOXR после исправления аннотаций (2026-11-29):
#   Felis_catus_OX2R  -> XP_003986299.2 (X1)
#   Equus_caballus_OX1R -> XP_070105987.1 (X4)
#   Xenopus_tropicalis_OX2R -> XP_002934896.3 без а.к. 1-16
# Конвейер тот же, что в rooted_tree.sh, но без аутгруппы (дерево неукоренённое).
set -euo pipefail
cd "$HOME/projects/hcrtr2-phylo"
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda activate phylo

echo "=== выравнивание (MAFFT L-INS-i) ==="
mafft --maxiterate 1000 --localpair --thread 8 \
  01_clean/noOXR.fasta > 02_align/noOXR_v2.aln.fasta

echo "=== обрезка (trimAl -automated1) ==="
trimal -in 02_align/noOXR_v2.aln.fasta -out 03_trim/noOXR_v2.trim.fasta \
  -automated1 -colnumbering > 03_trim/noOXR_v2.kept_columns.txt

echo "=== дерево (IQ-TREE) ==="
iqtree -s 03_trim/noOXR_v2.trim.fasta -m MFP --mset LG,WAG,JTT,VT \
  -B 1000 --alrt 1000 -T 8 --seed 12345 --prefix 04_tree/noOXR_v2 --redo
