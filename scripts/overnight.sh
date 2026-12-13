#!/bin/bash
set -uo pipefail
cd "$HOME/projects/hcrtr2-phylo"

QUERIES=(
  "(HCRTR1[Gene Name] OR HCRTR2[Gene Name]) AND Vertebrata[Organism] AND refseq[filter]"
  "orexin receptor[All Fields] AND Vertebrata[Organism] AND refseq[filter]"
  "orexin receptor[All Fields] AND Vertebrata[Organism]"
)

n=0
for q in "${QUERIES[@]}"; do
  echo "=== $(date) пробую запрос: $q"
  esearch -db protein -query "$q" | efetch -format fasta > 00_raw/hcrtr_family.fasta || true
  n=$(grep -c '^>' 00_raw/hcrtr_family.fasta || echo 0)
  echo "получено: $n"
  if [ "$n" -ge 10 ]; then break; fi
done

if [ "$n" -lt 10 ]; then echo "ни один запрос не сработал"; exit 1; fi

set -e
seqkit rmdup -s 00_raw/hcrtr_family.fasta > 01_clean/hcrtr_family.fasta
seqkit stats 01_clean/hcrtr_family.fasta

echo "=== $(date) выравнивание ==="
mafft --auto --thread 8 01_clean/hcrtr_family.fasta > 02_align/hcrtr_family.aln.fasta

echo "=== $(date) быстрое дерево ==="
iqtree -s 02_align/hcrtr_family.aln.fasta -m MFP -B 1000 --alrt 1000 \
  --prefix 04_tree/family_fast -T 8

echo "=== $(date) полный бутстрэп ==="
iqtree -s 02_align/hcrtr_family.aln.fasta -m MFP -b 500 \
  --prefix 04_tree/family_boot -T 8

echo "=== $(date) готово ==="
