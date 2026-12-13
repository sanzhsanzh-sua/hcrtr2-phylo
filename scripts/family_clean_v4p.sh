#!/bin/bash
# v4p (2026-12-01): дерево v4 + остатки OX1R трёх акул (01_clean/shark_ox1r_pseudo.fasta, scripts/shark_ox1r.sh).
# Обрывки (168–218 а.к., стопы→X) добавляются к обрезанному выравниванию v4 без сдвига колонок
# (mafft --addfragments --keeplength), топология v4 фиксируется ограничением (-g 04_tree/family_clean_v4.treefile):
# ищется только место трёх новых листьев (аналог EPA). Модель JTT+R8 как в v4, UFBoot+SH-aLRT 1000.
set -euo pipefail
cd "$HOME/projects/hcrtr2-phylo"
source "$HOME/miniforge3/etc/profile.d/conda.sh"; conda activate phylo
P=family_clean_v4p; TH=16
echo "=== $(date) старт ==="
mafft --quiet --addfragments 01_clean/shark_ox1r_pseudo.fasta --keeplength --thread $TH 03_trim/family_clean_v4.trim.fasta > 03_trim/$P.trim.fasta
echo "последовательностей: $(grep -c '>' 03_trim/$P.trim.fasta)"
grep -A1000 'OX1Rpseudo' 03_trim/$P.trim.fasta | awk '/^>/{if(s)print n, gsub(/[A-Z]/,"",s); n=$0; s=""; next}{s=s $0}END{print n, gsub(/[A-Z]/,"",s)}' | grep pseudo || true
OG=$(grep '^>' 03_trim/$P.trim.fasta | grep NPFFR | sed 's/^>//' | paste -sd, -)
iqtree -s 03_trim/$P.trim.fasta -m JTT+R8 -g 04_tree/family_clean_v4.treefile -B 1000 --alrt 1000 -T $TH --seed 12345 \
  -o "$OG" --prefix 04_tree/$P --redo
echo "=== $(date) готово ==="
