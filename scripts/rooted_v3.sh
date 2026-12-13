#!/bin/bash
# Укоренённое дерево v3 (2026-11-29): rooted_v2 + 5 OX1R хвостатых земноводных
# (01_clean/caudata_ox1r_trimmed.fasta, N-концы обрезаны до Met MDLPE…).
# Параметры те же, что в rooted_tree.sh / rooted_v2.sh.
set -euo pipefail
cd "$HOME/projects/hcrtr2-phylo"
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda activate phylo

echo "=== набор ==="
{ cat 01_clean/noOXR.fasta
  cat 01_clean/caudata_ox1r_trimmed.fasta
  seqkit grep -r -n -p NPFFR 01_clean/set_with_outgroup.fasta
} > 01_clean/set_rooted_v3.fasta
seqkit stats 01_clean/set_rooted_v3.fasta
[ "$(grep '^>' 01_clean/set_rooted_v3.fasta | sort | uniq -d | wc -l)" -eq 0 ] || { echo "дубликаты имён!"; exit 1; }

echo "=== выравнивание (MAFFT L-INS-i) ==="
mafft --maxiterate 1000 --localpair --thread 8 \
  01_clean/set_rooted_v3.fasta > 02_align/rooted_v3.aln.fasta

echo "=== обрезка (trimAl -automated1) ==="
trimal -in 02_align/rooted_v3.aln.fasta -out 03_trim/rooted_v3.trim.fasta -automated1

T=03_trim/rooted_v3.trim.fasta
OG=$(grep '^>' $T | grep NPFFR | sed 's/^>//' | paste -sd, -)
echo "аутгруппа: $OG"

echo "=== дерево (IQ-TREE) ==="
iqtree -s $T -m MFP --mset LG,WAG,JTT,VT \
  -B 1000 --alrt 1000 -T 8 --seed 12345 --prefix 04_tree/rooted_v3 -o "$OG" --redo

echo "=== проверка корня: дерево с ограничением OX1R | OX2R + AU-тест ==="
MODEL=$(grep 'Best-fit model' 04_tree/rooted_v3.log | awk '{print $3}')
OX1=$(grep '^>' $T | grep OX1R | sed 's/^>//' | paste -sd, -)
OX2=$(grep '^>' $T | grep OX2R | sed 's/^>//' | paste -sd, -)
echo "(($OX1),($OX2),($OG));" > 04_tree/rooted_v3.constraint.nwk
iqtree -s $T -m "$MODEL" -g 04_tree/rooted_v3.constraint.nwk -T 8 --seed 12345 \
  -o "$OG" --prefix 04_tree/rooted_v3_constr --redo
cat 04_tree/rooted_v3.treefile 04_tree/rooted_v3_constr.treefile > 04_tree/rooted_v3.candidates.nwk
iqtree -s $T -m "$MODEL" -z 04_tree/rooted_v3.candidates.nwk -n 0 -zb 10000 -au \
  -T 8 --seed 12345 --prefix 04_tree/rooted_v3_AU --redo
echo "=== готово ==="
