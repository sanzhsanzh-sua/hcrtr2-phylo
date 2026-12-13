#!/bin/bash
# v4 (2026-12-01): v3 + OX1R латимерии XP_064408156.1 (обрезан, 01_clean/latimeria_ox1r_trimmed.fasta).
# v3 (2026-11-30): как v2, но изоформа выбирается по k-мерам у родни (clean_family.py --kmer, порог 30) — исправляет укороченные/чужие изоформы OX2R завропсид (38–39 видов, напр. Zonotrichia albicollis X3→X2).
# v2: исключения 01_clean/family_exclude.txt, зебра X4 (обрезана), модель JTT+R8 (найдена ModelFinder в v1).
# Параллельно идёт запуск пользователя 04_tree/family_big (сырой набор 1248) — его не трогаем.
#  1. scripts/clean_family.py: 00_raw/hcrtr_family.fasta (1622) → 01_clean/family_clean.fasta
#  2. ручные исправления из малого набора (Xenopus OX2R, N-концы тритонов OX1R)
#  3. + NPFFR1/2 человека и мыши (аутгруппа)
#  4. MAFFT L-INS-i → trimAl -automated1 → IQ-TREE 3 (MFP LG/WAG/JTT/VT, UFBoot+SH-aLRT 1000)
#  5. проверки: монофилия OX1R/OX2R, корень по средней точке без аутгруппы
set -euo pipefail
cd "$HOME/projects/hcrtr2-phylo"
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda activate phylo
TH=12
P=family_clean_v4
echo "=== $(date) старт ==="

echo "=== 1. очистка ==="
python3 scripts/clean_family.py 00_raw/hcrtr_family.fasta 01_clean/$P.fasta 01_clean/family_exclude.txt --kmer

echo "=== 2. ручные исправления ==="
python3 - 01_clean/$P.fasta <<'EOF'
import sys, textwrap
f = sys.argv[1]
def rd(fn):
    d = {}; k = None
    for l in open(fn):
        l = l.rstrip('\n')
        if l.startswith('>'): k = l[1:]; d[k] = ''
        else: d[k] += l.strip()
    return d
fam = rd(f)
small = rd('01_clean/noOXR.fasta'); newt = rd('01_clean/caudata_ox1r_trimmed.fasta')
fix = {  # accession -> исправленная последовательность
  'XP_002934896.3': small['Xenopus_tropicalis_OX2R'],
  'XP_069079392.1': newt['Pleurodeles_waltl_OX1R'],
  'XP_078538218.1': newt['Lissotriton_helveticus_OX1R'],
  'XP_086810242.1': newt['Lissotriton_vulgaris_OX1R'],
  'XP_046517905.1': fam[[k for k in fam if 'XP_046517905.1' in k][0]][189:],  # зебра OX1R X4 без а.к. 1-189
}
n = 0
for k in fam:
    acc = k.split('|')[1]
    if acc in fix:
        assert fix[acc] in fam[k], acc   # исправление — подпоследовательность исходной
        print(f"  {k}: {len(fam[k])} -> {len(fix[acc])}"); fam[k] = fix[acc]; n += 1
assert n == len(fix), f"исправлено {n} из {len(fix)}"
with open(f, 'w') as o:
    for k, s in fam.items(): o.write(f">{k}\n" + "\n".join(textwrap.wrap(s, 60)) + "\n")
EOF

echo "=== 3. аутгруппа ==="
cat 01_clean/latimeria_ox1r_trimmed.fasta >> 01_clean/$P.fasta   # v4
seqkit grep -r -n -p NPFFR 01_clean/set_with_outgroup.fasta >> 01_clean/$P.fasta
seqkit stats 01_clean/$P.fasta
[ "$(grep '^>' 01_clean/$P.fasta | sort | uniq -d | wc -l)" -eq 0 ] || { echo "дубликаты имён!"; exit 1; }

echo "=== 4a. $(date) выравнивание MAFFT L-INS-i ==="
mafft --maxiterate 1000 --localpair --thread $TH 01_clean/$P.fasta > 02_align/$P.aln.fasta

echo "=== 4b. $(date) обрезка trimAl ==="
trimal -in 02_align/$P.aln.fasta -out 03_trim/$P.trim.fasta -automated1
T=03_trim/$P.trim.fasta
echo "колонок после обрезки: $(awk '/^>/{if(n++)exit;next}{l+=length($0)}END{print l}' $T)"
OG=$(grep '^>' $T | grep NPFFR | sed 's/^>//' | paste -sd, -)

echo "=== 4c. $(date) дерево IQ-TREE ==="
iqtree -s $T -m JTT+R8 -B 1000 --alrt 1000 -T $TH --seed 12345 \
  -o "$OG" --prefix 04_tree/$P --redo

echo "=== 5. $(date) проверки ==="
python3 scripts/midpoint_check.py 04_tree/$P.treefile > 04_tree/$P.midpoint.txt
python3 scripts/clade_check.py 04_tree/$P.treefile > 04_tree/$P.clades.txt
cat 04_tree/$P.clades.txt
head -3 04_tree/$P.midpoint.txt
echo "=== $(date) готово ==="
