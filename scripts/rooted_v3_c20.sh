#!/bin/bash
# rooted_v3 под профильной смешанной моделью LG+C20+F+G (как 04_tree/c20 раньше)
# + проверка корня: дерево с ограничением OX1R|OX2R и AU-тест под той же моделью.
set -euo pipefail
cd "$HOME/projects/hcrtr2-phylo"
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda activate phylo

T=03_trim/rooted_v3.trim.fasta
M="LG+C20+F+G"
OG=$(grep '^>' $T | grep NPFFR | sed 's/^>//' | paste -sd, -)

echo "=== ML-дерево $M ==="
iqtree -s $T -m $M -B 1000 --alrt 1000 -T 8 --seed 12345 -o "$OG" \
  --prefix 04_tree/rooted_v3_c20 --redo

echo "=== дерево с ограничением OX1R|OX2R ($M) ==="
iqtree -s $T -m $M -g 04_tree/rooted_v3.constraint.nwk -T 8 --seed 12345 -o "$OG" \
  --prefix 04_tree/rooted_v3_c20_constr --redo

echo "=== AU-тест ($M) ==="
cat 04_tree/rooted_v3_c20.treefile 04_tree/rooted_v3_c20_constr.treefile \
    04_tree/rooted_v3.treefile > 04_tree/rooted_v3_c20.candidates.nwk
iqtree -s $T -m $M -z 04_tree/rooted_v3_c20.candidates.nwk -n 0 -zb 10000 -au \
  -T 8 --seed 12345 --prefix 04_tree/rooted_v3_c20_AU --redo
echo "=== готово ==="
