#!/bin/bash
# Проверка положения корня OX1R/OX2R без аутгруппы: необратимая модель (NONREV) + --root-test (AU по всем корням).
# Набор: rooted_v3 без NPFFR + OX1R/OX2R латимерии + Protopterus + 10 хрящевых OX2R (01_clean/roottest.fasta). 2026-12-01.
set -euo pipefail
cd "$HOME/projects/hcrtr2-phylo"; source "$HOME/miniforge3/etc/profile.d/conda.sh"; conda activate phylo
mafft --quiet --maxiterate 1000 --localpair --thread 12 01_clean/roottest.fasta > 02_align/roottest.aln.fasta
trimal -in 02_align/roottest.aln.fasta -out 03_trim/roottest.trim.fasta -automated1
# 1) обычное дерево (обратимая модель) — для сравнения
iqtree -s 03_trim/roottest.trim.fasta -m JTT+G4 -B 1000 --alrt 1000 -T 12 --seed 12345 --prefix 04_tree/roottest_rev --redo --quiet
# 2) необратимая модель: корень оценивается из данных; rootstrap + AU-тест всех корней
iqtree -s 03_trim/roottest.trim.fasta -m NONREV+G4 -B 1000 -T 12 --seed 12345 --root-test -zb 10000 -au --prefix 04_tree/roottest_nonrev --redo --quiet
echo "=== roottest готово ==="
