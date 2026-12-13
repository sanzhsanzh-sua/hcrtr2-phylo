#!/usr/bin/env python3
"""Обрезка ложных N-концевых удлинений у OX2R птиц (ошибки аннотации RefSeq: старт выше канонического exon1). 2026-12-02.
Использование: trim_bird_nterm.py in_full.fasta out_full.fasta trimmed_aln.fasta log.tsv
Метод: птичьи белки (Aves по 01_clean/species_taxonomy.tsv) + Homo_sapiens_OX2R выравниваются mafft --auto;
канонический старт = колонка Met1 человека OX2R (MSGTKLED…), с которой начинается и большинство птиц (MSGTQPED…, Gallus).
Всё, что у птицы лежит левее этой колонки, отрезается. С-конец не трогается (у всех птиц одинаковый, ~19 aa длиннее человека).
Проверка: остатки обрезанного выравнивания (trimmed_aln, без гэпов) должны остаться подпоследовательностью — т.е. дерево не затронуто."""
import sys, subprocess, tempfile, os

fin, fout, trimaln, flog = sys.argv[1:5]
def rd(fn):
    s = {}; n = None
    for l in open(fn):
        l = l.strip()
        if l.startswith('>'): n = l[1:].split()[0]; s[n] = ''
        elif n: s[n] += l
    return s
tax = {}
for r in open('01_clean/species_taxonomy.tsv'):
    if r.startswith('#'): continue
    f = r.rstrip('\n').split('\t'); tax[f[0]] = f[1] if len(f) > 1 else ''
def isbird(k):
    w = k.split('|')[0].rsplit('_', 1)[0].split('_')
    for i in range(len(w), 1, -1):
        if ' '.join(w[:i]) in tax: return 'Aves' in tax[' '.join(w[:i])]
    return False

seqs = rd(fin)
HUM = next(k for k in rd('01_clean/family_clean_v4.fasta') if k.startswith('Homo_sapiens_OX2R'))
human = rd('01_clean/family_clean_v4.fasta')[HUM]
birds = [k for k in seqs if isbird(k)]
with tempfile.TemporaryDirectory() as d:
    fa = os.path.join(d, 'b.fa')
    with open(fa, 'w') as f:
        f.write(f'>HUMAN\n{human}\n'); [f.write(f'>{k}\n{seqs[k]}\n') for k in birds]
    aln = subprocess.run(['mafft', '--auto', '--quiet', '--thread', '8', fa], capture_output=True, text=True, check=True).stdout
A = {}; n = None
for l in aln.splitlines():
    if l.startswith('>'): n = l[1:]; A[n] = ''
    else: A[n] += l.strip()
col = next(j for j, c in enumerate(A['HUMAN']) if c != '-')   # колонка Met1 человека

# эталон птиц для сходства — Gallus gallus
REF = A[next(k for k in birds if k.startswith('Gallus_gallus_OX2R'))]
def homstart(a):
    """первая колонка >= col, с которой окно 10 непустых колонок совпадает с Gallus >= 70%"""
    cols = [j for j in range(col, len(a)) if a[j] != '-' and REF[j] != '-']
    for i in range(len(cols) - 10):
        w = cols[i:i + 10]
        if sum(a[j] == REF[j] for j in w) >= 7: return w[0]
    return col
trimmed = rd(trimaln); log = []
for k in birds:
    a = A[k]; c0 = col
    first = [j for j in range(col, len(a)) if a[j] != '-' and REF[j] != '-'][:30]
    note = ''
    if sum(a[j] == REF[j] for j in first) < 0.4 * len(first):   # начало после Met1 не похоже на OX2R → чужой участок
        c0 = homstart(a); note = f'чужой N-конец до колонки сходства; '
    cut = len(a[:c0].replace('-', ''))
    if cut == 0: continue
    old = seqs[k]; new = old[cut:]
    # проверка: задеты ли остатки обрезанного выравнивания (т.е. попадали ли отрезанные а.к. в дерево)
    # позиции остатков обрезанного выравнивания в полном белке: жадно справа налево (чтобы не прилипать к N-концу)
    u = trimmed[k].replace('-', ''); i = len(old); pos = []
    for ch in reversed(u):
        i = old.rfind(ch, 0, i); assert i >= 0, k; pos.append(i)
    used = sum(1 for p in pos if p < cut)
    if used: note += f'в дереве v4 было {used} а.к. отрезанного участка'
    tag = 'M' if new[0] == 'M' else 'нет Met'
    log.append((k, len(old), cut, len(new), new[:12], tag, note.rstrip('; ')))
    seqs[k] = new
with open(fout, 'w') as f:
    for k, v in seqs.items(): f.write(f'>{k}\n' + '\n'.join(v[i:i + 60] for i in range(0, len(v), 60)) + '\n')
with open(flog, 'w') as f:
    f.write('# id\tдлина_было\tотрезано_N\tдлина_стало\tновое_начало\tстарт\tзаметка\n')
    for r in log: f.write('\t'.join(map(str, r)) + '\n')
print(f'{fout}: птиц {len(birds)}, обрезано {len(log)}; лог {flog}')
