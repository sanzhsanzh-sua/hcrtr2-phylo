#!/bin/bash
# v5 (2026-12-03): v4 + 11 OX1R нетелеостных рыб и акул (NCBI Gene «orexin/Hypocretin receptor type 1(-like)»,
#   проверены blastp: ближе к OX1R, 71–78%) + исправления птиц + остатки ψOX1R акул.
#   1. 01_clean/family_clean_v4.fasta (1096 + 4 NPFFR, уже с ручными исправлениями v4)
#   2. у 21 птицы отрезан лишний N-конец (04_tree/family_clean_v4_bird_nterm.tsv, scripts/trim_bird_nterm.py;
#      в т.ч. чужие участки Apteryx_rowi −93 и Athene_cunicularia −163)
#   3. + новые OX1R: 00_raw/ncbi_2026-12-03/{ox1r_like_nonmammal,lep1}.fasta, по одному белку на вид (все изоформы
#      каждого вида идентичны); N-концы не трогались (у акул +23–37 а.к. перед стартом OX1R человека — оставлены, trimAl режет)
#   4. MAFFT L-INS-i → trimAl -automated1 → + ψOX1R (mafft --addfragments --keeplength) → IQ-TREE JTT+R8 (свободный поиск)
set -euo pipefail
cd "$HOME/projects/hcrtr2-phylo"
source "$HOME/miniforge3/etc/profile.d/conda.sh"; conda activate phylo
P=family_clean_v5; TH=16
echo "=== $(date) старт ==="
python3 - <<'EOF'
import textwrap
def rd(fn):
    d = {}; t = {}; k = None
    for l in open(fn):
        l = l.rstrip('\n')
        if l.startswith('>'): k = l[1:].split()[0]; d[k] = ''; t[k] = l
        elif k: d[k] += l.strip()
    return d, t
fam, _ = rd('01_clean/family_clean_v4.fasta')
# 2. птицы
n = 0
for l in open('04_tree/family_clean_v4_bird_nterm.tsv'):
    if l.startswith('#'): continue
    f = l.rstrip('\n').split('\t'); k, old, cut = f[0], int(f[1]), int(f[2])
    assert len(fam[k]) == old, k
    fam[k] = fam[k][cut:]; n += 1
print('птиц обрезано', n)
# 3. новые OX1R
NEW = ['Polypterus senegalus', 'Erpetoichthys calabaricus', 'Acipenser ruthenus', 'Polyodon spathula',
       'Lepisosteus oculatus', 'Lepisosteus platostomus', 'Atractosteus spatula', 'Amia ocellicauda',
       'Carcharhinus amblyrhynchos', 'Mustelus asterias', 'Pristiophorus japonicus']
src, tt = rd('00_raw/ncbi_2026-12-03/ox1r_like_nonmammal.fasta')
s2, t2 = rd('00_raw/ncbi_2026-12-03/lep1.fa'); src.update(s2); tt.update(t2)
for sp in NEW:
    ks = [k for k in src if tt[k].endswith(f'[{sp}]')]
    assert len({src[k] for k in ks}) == 1, sp
    k = sorted(ks)[-1]; name = f"{sp.replace(' ', '_')}_OX1R|{k}"
    assert name not in fam; fam[name] = src[k]; print('  +', name, len(src[k]))
with open('01_clean/family_clean_v5.fasta', 'w') as o:
    for k, s in fam.items(): o.write(f">{k}\n" + "\n".join(textwrap.wrap(s, 60)) + "\n")
print('всего', len(fam))
EOF
[ "$(grep '^>' 01_clean/$P.fasta | sort | uniq -d | wc -l)" -eq 0 ] || { echo "дубликаты имён!"; exit 1; }

echo "=== $(date) MAFFT L-INS-i ==="
mafft --maxiterate 1000 --localpair --thread $TH 01_clean/$P.fasta > 02_align/$P.aln.fasta
echo "=== $(date) trimAl ==="
trimal -in 02_align/$P.aln.fasta -out 03_trim/$P.core.trim.fasta -automated1
echo "колонок: $(awk '/^>/{if(n++)exit;next}{l+=length($0)}END{print l}' 03_trim/$P.core.trim.fasta)"
mafft --quiet --addfragments 01_clean/shark_ox1r_pseudo.fasta --keeplength --thread $TH 03_trim/$P.core.trim.fasta > 03_trim/$P.trim.fasta
echo "с ψOX1R: $(grep -c '>' 03_trim/$P.trim.fasta) последовательностей"
OG=$(grep '^>' 03_trim/$P.trim.fasta | grep NPFFR | sed 's/^>//' | paste -sd, -)
echo "=== $(date) IQ-TREE ==="
iqtree -s 03_trim/$P.trim.fasta -m JTT+R8 -B 1000 --alrt 1000 -T $TH --seed 12345 -o "$OG" --prefix 04_tree/$P --redo
echo "=== $(date) проверки ==="
python3 scripts/clade_check.py 04_tree/$P.treefile > 04_tree/$P.clades.txt || true
cat 04_tree/$P.clades.txt
echo "=== $(date) готово ==="
