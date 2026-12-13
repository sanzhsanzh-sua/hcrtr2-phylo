#!/usr/bin/env python3
"""Очистка набора семейства орексиновых рецепторов.
вход:  00_raw/hcrtr_family.fasta (все записи; rmdup -s удалял одинаковые последовательности разных видов)
выход: 01_clean/family_clean.fasta  — одна изоформа на вид и тип рецептора
       01_clean/family_clean.report.tsv — судьба каждой записи (оставлена / почему убрана)

Правила:
 1. только орексиновые/гипокретиновые рецепторы (убираются SPATS2, CD200R1 и т.п.)
 2. убираются 'partial' и 'LOW QUALITY PROTEIN'
 3. убираются фрагменты короче 80% длины человеческого белка (OX1R 425, OX2R 444)
 4. на вид × тип остаётся изоформа с длиной, ближайшей к человеческой
    (при равенстве: NP_ раньше XP_, затем меньший номер) — так выбраны бы
    кошка X1 и лошадь X4, исправленные вручную в малом наборе.
"""
import re, sys, textwrap
REF = {'OX1R': 425, 'OX2R': 444}
src = sys.argv[1] if len(sys.argv) > 1 else '00_raw/hcrtr_family.fasta'
out_fa = sys.argv[2] if len(sys.argv) > 2 else '01_clean/family_clean.fasta'
out_rep = out_fa.replace('.fasta', '.report.tsv')
# необязательный 3-й аргумент: файл исключений (accession<TAB>причина, # — комментарий)
EXCL = {}
if len(sys.argv) > 3:
    for l in open(sys.argv[3]):
        if l.strip() and not l.startswith('#'):
            a, _, why = l.rstrip('\n').partition('\t'); EXCL[a] = why

recs = []; h = None
for l in open(src):
    l = l.rstrip('\n')
    if l.startswith('>'): h = l[1:]; recs.append([h, ''])
    else: recs[-1][1] += l.strip().replace('-', '')

def rtype(t):
    t = t.lower()
    if not re.search(r'orexin|hypocretin', t): return None
    if re.search(r'type 1|receptor 1\b', t): return 'OX1R'
    if re.search(r'type 2|receptor 2\b', t): return 'OX2R'
    return '?'

rep = []; groups = {}
for h, s in recs:
    acc = h.split()[0]
    m = re.search(r'\[([^][]*)\]$', h); sp = m.group(1) if m else '?'
    t = rtype(h); L = len(s)
    why = None
    if acc in EXCL: why = 'исключена вручную'
    elif t is None: why = 'не орексиновый рецептор'
    elif t == '?': why = 'тип не определён'
    elif 'partial' in h: why = 'partial'
    elif 'LOW QUALITY' in h: why = 'LOW QUALITY'
    elif L < 0.8 * REF[t]: why = 'фрагмент <80%'
    if why: rep.append((acc, sp, t or '-', L, 'убрана: ' + why, h)); continue
    groups.setdefault((sp, t), []).append((abs(L - REF[t]), 0 if acc.startswith('NP_') else 1, acc, L, h, s))

kept = []
for (sp, t), lst in groups.items():
    lst.sort()
    for i, (d, _, acc, L, h, s) in enumerate(lst):
        if i == 0: kept.append((sp, t, acc, L, s)); rep.append((acc, sp, t, L, 'оставлена', h))
        else: rep.append((acc, sp, t, L, f'убрана: другая изоформа (оставлена {lst[0][2]})', h))

with open(out_fa, 'w') as f:
    for sp, t, acc, L, s in sorted(kept):
        f.write(f">{sp.replace(' ', '_')}_{t}|{acc}\n" + "\n".join(textwrap.wrap(s, 60)) + "\n")
with open(out_rep, 'w') as f:
    f.write("accession\tspecies\ttype\tlen\tstatus\theader\n")
    for r in rep: f.write("\t".join(map(str, r)) + "\n")

from collections import Counter
c = Counter(r[4].split(' (')[0] for r in rep)
print(f"вход: {len(recs)}")
for k, v in c.most_common(): print(f"  {v:5}  {k}")
print(f"итог: {len(kept)}  (OX1R {sum(k[1]=='OX1R' for k in kept)}, OX2R {sum(k[1]=='OX2R' for k in kept)}, видов {len({k[0] for k in kept})})")
long_ = [(k[0], k[1], k[2], k[3]) for k in kept if k[3] > 1.2 * REF[k[1]]]
print(f"оставлены, но длиннее 120% человеческого ({len(long_)}; лишнее должен срезать trimAl):")
for x in sorted(long_, key=lambda x: -x[3])[:15]: print("   ", *x)
