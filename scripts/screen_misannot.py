#!/usr/bin/env python3
"""Скрининг ошибок аннотации (сдвиг рамки, чужой экзон) в выравнивании семейства.
Для каждой последовательности находит ближайшего соседа того же типа (OX1R/OX2R)
по идентичности на общих позициях и сравнивает их окнами по 30 а.к.
Подозрительна: общая идентичность с соседом высокая, но есть окно с низкой —
локальный участок «чужой», хотя белок в целом свой.
Концы (по 40 а.к. с каждой стороны) не проверяются: их и так режет trimAl.
Окна, где у соседа пропуск (вставка), не флагуются — это не замены.
Запуск (нужен numpy, окружение struct):
  python3 scripts/screen_misannot.py 02_align/family_clean.aln.fasta > отчёт.tsv
"""
import sys
import numpy as np

WIN, TERM, MIN_NN, LOW, MIN_CMP = 30, 40, 0.85, 0.50, 15

names, seqs = [], []
for l in open(sys.argv[1]):
    l = l.strip()
    if l.startswith('>'): names.append(l[1:]); seqs.append([])
    else: seqs[-1].append(l)
A = np.array([np.frombuffer(''.join(s).encode(), dtype=np.uint8) for s in seqs])
GAP = ord('-')
nongap = A != GAP
typ = np.array(['NPFFR' if 'NPFFR' in n else 'OX1R' if 'OX1R' in n else 'OX2R' for n in names])

print("name\ttype\tnn\tnn_ident\tworst_window\tworst_ident\tlow_windows")
for i in range(len(names)):
    if typ[i] == 'NPFFR': continue
    same = np.where((typ == typ[i]) & (np.arange(len(names)) != i))[0]
    both = nongap[same] & nongap[i]
    match = (A[same] == A[i]) & both
    nb = both.sum(1); nm = match.sum(1)
    ok = nb >= 300
    if not ok.any(): continue
    idt = np.where(ok, nm / np.maximum(nb, 1), 0)
    j = same[idt.argmax()]; nn_id = idt.max()
    # окна в координатах последовательности i
    cols = np.where(nongap[i])[0]
    inner = cols[TERM:len(cols) - TERM]
    wins = []
    for k in range(0, len(inner) - WIN + 1, WIN // 2):
        c = inner[k:k + WIN]
        cmp_ = nongap[j][c]
        n = cmp_.sum()
        if n < MIN_CMP: continue  # у соседа тут дыра = вставка у этой последовательности (её режет trimAl)
        wins.append((k + TERM + 1, float((A[i][c] == A[j][c])[cmp_].mean()), n))
    low = [(p, v) for p, v, n in wins if v < LOW]
    worst = min(wins, key=lambda w: w[1]) if wins else (0, 1.0, 0)
    flag = nn_id >= MIN_NN and low
    print(f"{names[i]}\t{typ[i]}\t{names[j]}\t{nn_id:.3f}\t{worst[0]}-{worst[0] + WIN - 1}\t{worst[1]:.2f}\t"
          + (";".join(f"{p}-{p + WIN - 1}:{v:.2f}" for p, v in low) if flag else ""))
