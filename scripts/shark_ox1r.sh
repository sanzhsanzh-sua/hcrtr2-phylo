#!/bin/bash
# Остатки OX1R у акул и их положение на дереве. 2026-12-01.
# 1) геномы: scripts/get_genomes.sh GCF_902713615.2:Scyliorhinus_canicula GCF_030684315.1:Stegostoma_tigrinum GCF_017639515.1:Carcharodon_carcharias GCF_018977255.1:Callorhinchus_milii
#    tblastn: scripts/blast_hcrtr1.sh <виды>; участки: scripts/blast_loci.py <вид>; синтения: scripts/synteny.py <виды> > 06_blast/synteny_all.txt
# 2) участки у pef1 (HCRTR1-окружение) -> 06_blast/<вид>_ox1r_pseudo_region.fa; неперекрывающиеся HSP OX1R_Homo -> 01_clean/shark_ox1r_pseudo.fasta (стопы -> X)
# 3) добавление к выравниванию root-test (03_trim/roottest.trim.fasta), ML + AU-тест гипотез:
#    P_H1: остатки внутри/рядом с OX1R; P_H2: внутри OX2R хрящевых рыб (акулий дубликат OX2R); P_H3: внутри OX2R
set -euo pipefail
cd "$HOME/projects/hcrtr2-phylo"; source "$HOME/miniforge3/etc/profile.d/conda.sh"; conda activate phylo
SP=$(mktemp -d); seqkit grep -r -p 'OX1R_Homo' 06_blast/queries.fasta > $SP/qh.fa
for x in Scyliorhinus_canicula:NC_052146.1:109385000-109413000 Stegostoma_tigrinum:NC_081377.1:33860000-33900000 Carcharodon_carcharias:NC_054485.1:17560000-17595000; do
  IFS=: read sp s r <<< "$x"
  blastdbcmd -db 06_blast/db/$sp -entry $s -range $r > 06_blast/${sp}_ox1r_pseudo_region.fa
done
# (сборка 01_clean/shark_ox1r_pseudo.fasta и гипотезы P_H*.nwk — см. CLAUDE.md, раздел «Синтения с акулой»)
cd 05_place
mafft --quiet --addfragments ../01_clean/shark_ox1r_pseudo.fasta --keeplength --thread 12 ../03_trim/roottest.trim.fasta > place3.aln.fasta
iqtree -s place3.aln.fasta -m JTT+G4 -B 1000 --alrt 1000 -T 12 --seed 12345 --prefix free3 --redo --quiet
for h in P_H1 P_H2 P_H3; do iqtree -s place3.aln.fasta -m JTT+G4 -g $h.nwk -T 12 --seed 12345 --prefix $h --redo --quiet; done
cat free3.treefile P_H1.treefile P_H2.treefile P_H3.treefile > cand3.trees
iqtree -s place3.aln.fasta -m JTT+G4 -z cand3.trees -n 0 -zb 10000 -au -T 12 --seed 12345 --prefix autest3 --redo --quiet
