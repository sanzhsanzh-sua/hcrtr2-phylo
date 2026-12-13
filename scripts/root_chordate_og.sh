#!/bin/bash
# Укоренение по ближней аутгруппе (замечание рецензента, 2026-12-07): вместо насыщенного NPFFR — орексиновые рецепторы
# беспозвоночных хордовых и полухордовых (возникли до 2R):
#   ланцетник Branchiostoma lanceolatum XP_066273536.1 и гибрид B. floridae×belcheri XP_078701028.1 (второй паралог),
#   асцидия Ciona intestinalis XP_078495915.1, кишечнодышащее Saccoglossus kowalevskii NP_001161621.1
#   (blastp к OX1R/OX2R 44–50%, Ciona 37–40%; NPFFR ~30%). Источник: 00_raw/ncbi_2026-12-07/chordate_og.fasta.
# Набор: 04_tree/family_clean_v5_orders_full.fasta (по 1 представителю на тип × отряд) без ψOX1R → 160 + 4.
# MAFFT L-INS-i → trimAl -automated1 → IQ-TREE ModelFinder (JTT/LG/WAG) + UFBoot/SH-aLRT 1000 → 05_root/og.*
# Затем AU: корень между OX1R|OX2R против корня внутри OX2R (дупликация после хрящевых и др.) — scripts/root_og_au.py.
set -euo pipefail
cd "$HOME/projects/hcrtr2-phylo"
source "$HOME/miniforge3/etc/profile.d/conda.sh"; conda activate phylo
mkdir -p 05_root; P=05_root/og
grep -v '^$' 04_tree/family_clean_v5_orders_full.fasta | awk '/^>/{keep = ($0 !~ /psiOX1R/)} keep' > $P.in.fasta
cat 00_raw/ncbi_2026-12-07/chordate_og.fasta >> $P.in.fasta
echo "последовательностей: $(grep -c '>' $P.in.fasta)"
mafft --maxiterate 1000 --localpair --thread 16 --quiet $P.in.fasta > $P.aln.fasta
trimal -in $P.aln.fasta -out $P.trim.fasta -automated1
echo "колонок: $(awk '/^>/{if(n++)exit;next}{l+=length($0)}END{print l}' $P.trim.fasta)"
OG=$(grep '^>' $P.trim.fasta | grep -E 'OG_' | sed 's/^>//' | paste -sd, -)
iqtree -s $P.trim.fasta -m MFP -mset JTT,LG,WAG -B 1000 --alrt 1000 -T 16 --seed 12345 -o "$OG" --prefix $P --redo --quiet
grep -E "Best-fit|Log-likelihood of the tree" $P.iqtree
