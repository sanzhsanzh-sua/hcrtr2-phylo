#!/usr/bin/env python3
"""Заменить гэпами чужой N-конец Apteryx rowi и Athene cunicularia в выравнивании. 2026-12-02.
Использование: fix_bird_junk.py in.aln.fasta out.aln.fasta
Чужой участок = первые N а.к. полного белка (01_clean/family_clean_v4.fasta), N из журнала trim_bird_nterm.py
(04_tree/family_clean_v4_bird_nterm.tsv): Apteryx_rowi XP_025930047.1 — 93, Athene_cunicularia XP_026699858.1 — 163.
Остатки выравнивания сопоставляются с полным белком жадно справа налево; те, что попали в первые N, → '-'.
Колонки не удаляются и не сдвигаются."""
import sys
fin, fout = sys.argv[1:3]
CUT = {}
for l in open('04_tree/family_clean_v4_bird_nterm.tsv'):
    if l.startswith('#'): continue
    f = l.rstrip('\n').split('\t')
    if f[0].startswith(('Apteryx_rowi_OX2R', 'Athene_cunicularia_OX2R')): CUT[f[0]] = int(f[2])
assert len(CUT) == 2, CUT
def rd(fn):
    d = {}; k = None; order = []
    for l in open(fn):
        l = l.rstrip('\n')
        if l.startswith('>'): k = l[1:]; d[k] = ''; order.append(k)
        elif k: d[k] += l.strip()
    return d, order
full, _ = rd('01_clean/family_clean_v4.fasta')
full = {k.split()[0]: v for k, v in full.items()}
aln, order = rd(fin)
for k, cut in CUT.items():
    a = list(aln[k]); prot = full[k]
    cols = [j for j, c in enumerate(a) if c != '-']
    i = len(prot); n = 0
    for j in reversed(cols):
        i = prot.rfind(a[j], 0, i); assert i >= 0, k
        if i < cut: a[j] = '-'; n += 1
    aln[k] = ''.join(a)
    print(f'{k}: убрано {n} а.к. (осталось {len(cols) - n} из {len(cols)})')
with open(fout, 'w') as f:
    for k in order: f.write(f'>{k}\n' + '\n'.join(aln[k][j:j + 60] for j in range(0, len(aln[k]), 60)) + '\n')
