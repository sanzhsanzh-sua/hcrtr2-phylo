#!/usr/bin/env python3
"""Проверка дерева семейства: монофилия OX1R / OX2R, «чужаки», самые длинные концевые ветки.
Использование: clade_check.py tree.nwk  (имена листьев содержат OX1R / OX2R / NPFFR)"""
import re, sys
s = open(sys.argv[1]).read().strip().rstrip(';'); i = 0
def node():
    global i
    ch = []
    if s[i] == '(':
        i += 1
        while True:
            ch.append(node())
            if s[i] == ',': i += 1; continue
            if s[i] == ')': i += 1; break
    m = re.match(r"([^:,();]*)(?::([0-9.eE-]+))?", s[i:]); i += m.end()
    return {'ch': ch, 'lab': m.group(1), 'len': float(m.group(2) or 0)}
t = node()
def leaves(n): return [n['lab']] if not n['ch'] else sum((leaves(c) for c in n['ch']), [])
clades = []
def walk(n):
    if n['ch']:
        clades.append((frozenset(leaves(n)), n['lab'], n['len'])); [walk(c) for c in n['ch']]
walk(t)
allL = frozenset(leaves(t))
def typ(l): return 'NPFFR' if 'NPFFR' in l else 'OX1R' if 'OX1R' in l else 'OX2R' if 'OX2R' in l else '?'
print(f"листьев: {len(allL)}  " + ", ".join(f"{k} {sum(typ(l)==k for l in allL)}" for k in ('OX1R', 'OX2R', 'NPFFR', '?')))
ing = frozenset(l for l in allL if typ(l) != 'NPFFR')
print("(OX1R/OX2R проверяются в неукоренённом дереве без NPFFR: ищется разрез, отделяющий ровно этот тип)")
for k in ('OX1R', 'OX2R', 'NPFFR'):
    U = allL if k == 'NPFFR' else ing
    clades_k = [(c[0] & U, c[1], c[2]) for c in clades]
    tgt = frozenset(l for l in U if typ(l) == k)
    hit = [c for c in clades_k if c[0] == tgt or (U - c[0]) == tgt]
    if hit:
        print(f"{k}: монофилетичен, поддержка {hit[0][1] or '—'}, ветка {hit[0][2]:.3f}")
        continue
    # наименьшая клада (в любой ориентации), содержащая все k
    cands = [c[0] for c in clades_k if tgt <= c[0]] + [U - c[0] for c in clades_k if tgt <= (U - c[0])]
    best = min(cands, key=len)
    intr = sorted(best - tgt)
    # и наибольшая чистая клада k
    pure = max((c for c in clades_k if c[0] and c[0] <= tgt), key=lambda c: len(c[0]), default=None)
    print(f"{k}: НЕ монофилетичен; в минимальную кладу затесались {len(intr)}: " + ", ".join(intr[:25]) + (" …" if len(intr) > 25 else ""))
    if pure: print(f"    крупнейшая чистая клада {k}: {len(pure[0])} из {len(tgt)}, поддержка {pure[1]}")
    print(f"    вне её: " + ", ".join(sorted(tgt - pure[0])[:40]) if pure else "")
tips = []
def tipwalk(n):
    if not n['ch']: tips.append((n['len'], n['lab']))
    for c in n['ch']: tipwalk(c)
tipwalk(t); tips.sort(reverse=True)
med = sorted(x for x, _ in tips)[len(tips) // 2]
print(f"концевые ветки: медиана {med:.3f}; 15 самых длинных:")
for ln, lab in tips[:15]: print(f"   {ln:7.3f}  {lab}")
