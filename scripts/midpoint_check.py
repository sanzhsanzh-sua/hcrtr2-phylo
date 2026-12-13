#!/usr/bin/env python3
"""Корень по средней точке (midpoint) для дерева без внешней группы.
Использование: midpoint_check.py tree.nwk [шаблон_аутгруппы=NPFFR]
Удаляет листья с шаблоном в имени, находит самую длинную путь-пару листьев,
ставит корень на её середину и печатает, какие листья по какую сторону корня."""
import re, sys
from collections import defaultdict

def parse(s):
    s = s.strip().rstrip(';'); i = 0; nid = [0]; edges = defaultdict(dict); names = {}
    def new():
        nid[0] += 1; return nid[0]
    def node():
        nonlocal i
        me = new(); kids = []
        if s[i] == '(':
            i += 1
            while True:
                kids.append(node())
                if s[i] == ',': i += 1; continue
                if s[i] == ')': i += 1; break
        m = re.match(r"([^:,();]*)(?::([0-9.eE-]+))?", s[i:]); i += m.end()
        if not kids: names[me] = m.group(1)
        for k, ln in kids:
            edges[me][k] = ln; edges[k][me] = ln
        return me, float(m.group(2) or 0)
    node()
    return edges, names

def prune(edges, names, pat):
    for n in [n for n, nm in names.items() if pat in nm]:
        for nb in list(edges[n]): del edges[nb][n]
        del edges[n]; del names[n]
    # убрать висячие внутренние узлы
    changed = True
    while changed:
        changed = False
        for n in list(edges):
            if n not in names and len(edges[n]) <= 1:
                for nb in list(edges[n]): del edges[nb][n]
                del edges[n]; changed = True

def far(edges, src):
    dist = {src: 0.0}; prev = {src: None}; st = [src]
    while st:
        u = st.pop()
        for v, w in edges[u].items():
            if v not in dist: dist[v] = dist[u] + w; prev[v] = u; st.append(v)
    return dist, prev

def leaves_side(edges, names, a, b):
    """листья, достижимые из a, не проходя через ребро a-b"""
    seen = {a, b}; st = [a]; out = []
    while st:
        u = st.pop()
        if u in names: out.append(names[u])
        for v in edges[u]:
            if v not in seen: seen.add(v); st.append(v)
    return sorted(out)

edges, names = parse(open(sys.argv[1]).read())
prune(edges, names, sys.argv[2] if len(sys.argv) > 2 else 'NPFFR')
leaf = next(iter(names))
d1, _ = far(edges, leaf); A = max(names, key=lambda n: d1[n])
dA, prev = far(edges, A); B = max(names, key=lambda n: dA[n])
half = dA[B] / 2
path = [B]
while path[-1] != A: path.append(prev[path[-1]])
path = path[::-1]  # A -> B
for u, v in zip(path, path[1:]):
    if dA[v] >= half:
        side1 = leaves_side(edges, names, u, v); side2 = leaves_side(edges, names, v, u)
        print(f"самый длинный путь: {names[A]} — {names[B]} = {dA[B]:.3f}")
        print(f"корень на ребре, {half - dA[u]:.3f} от одного конца (длина ребра {edges[u][v]:.3f})")
        for nm, sd in (("сторона 1", side1), ("сторона 2", side2)):
            c1 = sum('OX1R' in x for x in sd); c2 = sum('OX2R' in x for x in sd)
            print(f"{nm}: {len(sd)} листьев — OX1R {c1}, OX2R {c2}")
        for nm, sd in (("сторона 1", side1), ("сторона 2", side2)):
            print(f"{nm} ({len(sd)}): " + ", ".join(sd))
        break
