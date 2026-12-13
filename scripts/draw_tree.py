#!/usr/bin/env python3
"""Круговой рисунок дерева семейства в SVG (без внешних библиотек).
Использование: draw_tree.py tree.treefile out.svg [заголовок]
 - NPFFR удаляются, корень по средней точке (как scripts/midpoint_check.py);
 - ветки окрашены по типу: OX1R / OX2R; клада со смесью типов — серая;
 - внешнее кольцо — тип листа; точка на узле — поддержка UFBoot >= 95 (только для узлов с >= 10 листьями);
 - подписи листьев мелкие (читаются при увеличении); человек выделен;
 - внешнее кольцо — крупные группы позвоночных по NCBI Taxonomy (4-й аргумент, по умолчанию
   01_clean/species_taxonomy.tsv: species<TAB>lineage); подписаны отрезки >= MINRUN листьев."""
import re, sys, math
PARALOG = '--paralog-root' in sys.argv  # корень на середину ветки OX1R | OX2R вместо midpoint
sys.argv = [a for a in sys.argv if a != '--paralog-root']
from collections import defaultdict

src, out = sys.argv[1], sys.argv[2]
title = sys.argv[3] if len(sys.argv) > 3 else src
taxf = sys.argv[4] if len(sys.argv) > 4 else '01_clean/species_taxonomy.tsv'
GROUPS = [('Mammalia', 'Млекопитающие', '#e9c46a'), ('Aves', 'Птицы', '#8ab17d'), ('Crocodylia', 'Крокодилы', '#6d597a'),
          ('Testudines', 'Черепахи', '#b56576'), ('Lepidosauria', 'Чешуйчатые', '#e76f51'), ('Amphibia', 'Амфибии', '#2a9d8f'),
          ('Coelacanthiformes', 'Целакант', '#264653'), ('Dipnomorpha', 'Двоякодышащие', '#577590'),
          ('Teleostei', 'Костистые рыбы', '#90bede'), ('Actinopterygii', 'Др. лучепёрые', '#4d7ea8'),
          ('Chondrichthyes', 'Хрящевые рыбы', '#7f7f7f'), ('Cyclostomata', 'Круглоротые', '#3d3d3d')]
GCOL = {r: c for _, r, c in GROUPS}
MINRUN = 1  # подписывать все отрезки (мелкие — мелким шрифтом)
TAX = {}
try:
    for l in open(taxf):
        if l.startswith(('#', 'species\t')) or '\t' not in l: continue
        sp_, lin = l.rstrip('\n').split('\t', 1)
        TAX[sp_] = next((r for k, r, _ in GROUPS if re.search(r'\b' + k + r'\b', lin)), None)
except FileNotFoundError:
    pass
COL = {'OX1R': '#d1495b', 'OX2R': '#2e86ab', 'mix': '#9a9a9a'}

# --- разбор Newick в неориентированный граф, поддержка хранится на ребре
s = open(src).read().strip().rstrip(';'); i = 0
edges = defaultdict(dict); names = {}; sup = {}; nid = [0]
def node():
    global i
    nid[0] += 1; me = nid[0]; kids = []
    if s[i] == '(':
        i += 1
        while True:
            kids.append(node())
            if s[i] == ',': i += 1; continue
            if s[i] == ')': i += 1; break
    m = re.match(r"([^:,();]*)(?::([0-9.eE-]+))?", s[i:]); i += m.end()
    lab = m.group(1)
    if not kids: names[me] = lab
    for k, ln, klab in kids:
        edges[me][k] = ln; edges[k][me] = ln
        if klab and k not in names:
            nums = re.findall(r'[0-9.]+', klab)
            if nums: sup[frozenset((me, k))] = float(nums[-1])  # UFBoot — последнее число в "SH/UF"
    return me, float(m.group(2) or 0), lab
node()

# --- удалить NPFFR и висячие/проходные узлы
for n in [n for n, nm in names.items() if 'NPFFR' in nm]:
    for nb in list(edges[n]): del edges[nb][n]
    del edges[n]; del names[n]
changed = True
while changed:
    changed = False
    for n in list(edges):
        if n in names: continue
        nb = list(edges[n])
        if len(nb) <= 1:
            for x in nb: del edges[x][n]
            del edges[n]; changed = True
        elif len(nb) == 2:  # склеить две ветки
            a, b = nb; L = edges[n][a] + edges[n][b]
            sp = sup.get(frozenset((n, a))) or sup.get(frozenset((n, b)))
            del edges[a][n]; del edges[b][n]; del edges[n]
            edges[a][b] = L; edges[b][a] = L
            if sp is not None: sup[frozenset((a, b))] = sp
            changed = True

# --- midpoint
def far(src_):
    dist = {src_: 0.0}; prev = {src_: None}; st = [src_]
    while st:
        u = st.pop()
        for v, w in edges[u].items():
            if v not in dist: dist[v] = dist[u] + w; prev[v] = u; st.append(v)
    return dist, prev
d1, _ = far(next(iter(names))); A = max(names, key=lambda n: d1[n])
dA, prev = far(A); B = max(names, key=lambda n: dA[n]); half = dA[B] / 2
path = [B]
while path[-1] != A: path.append(prev[path[-1]])
path = path[::-1]
for u, v in zip(path, path[1:]):
    if dA[v] >= half: break
L = edges[u][v]; x = half - dA[u]
if PARALOG:  # ребро, отделяющее ровно все OX1R
    ox1 = {n for n, nm in names.items() if '_OX1R' in nm}
    def side(a, b):
        seen = {a, b}; st = [a]; out = set()
        while st:
            w = st.pop()
            if w in names: out.add(w)
            for y in edges[w]:
                if y not in seen: seen.add(y); st.append(y)
        return out
    for a_ in list(edges):
        for b_ in edges[a_]:
            if a_ < b_ and side(b_, a_) in (ox1, set(names) - ox1):
                u, v = a_, b_; break
        else: continue
        break
    else: sys.exit('нет ребра OX1R | OX2R')
    L = edges[u][v]; x = L / 2
sp = sup.get(frozenset((u, v)))
ROOT = 0
ROOT_SUP = sp  # поддержка разреза, на котором стоит корень (OX1R | OX2R)
del edges[u][v]; del edges[v][u]
edges[ROOT][u] = x; edges[u][ROOT] = x; edges[ROOT][v] = L - x; edges[v][ROOT] = L - x
if sp is not None: sup[frozenset((ROOT, u))] = sup[frozenset((ROOT, v))] = sp

# --- ориентированное дерево
children = defaultdict(list); depth = {ROOT: 0.0}; parent = {ROOT: None}; order = [ROOT]; st = [ROOT]
while st:
    p = st.pop()
    for c, w in edges[p].items():
        if c in depth: continue
        depth[c] = depth[p] + w; parent[c] = p; children[p].append(c); st.append(c); order.append(c)
def typ(nm): return 'OX1R' if '_OX1R' in nm else 'OX2R' if '_OX2R' in nm else '?'
ntype = {}; nleaf = {}
for n in reversed(order):
    if n in names: ntype[n] = typ(names[n]); nleaf[n] = 1
    else:
        ts = {ntype[c] for c in children[n]}
        ntype[n] = ts.pop() if len(ts) == 1 else 'mix'; nleaf[n] = sum(nleaf[c] for c in children[n])
# порядок листьев: сначала меньшие клады (лесенкой)
def ladder(n):
    for c in children[n]: ladder(c)
    children[n].sort(key=lambda c: nleaf[c])
ladder(ROOT)
leaves = []
def collect(n):
    if n in names: leaves.append(n)
    for c in children[n]: collect(c)
collect(ROOT)
N = len(leaves)
GAP = 0.06  # доля круга под разрыв (для заголовка шкалы)
ang = {}
for k, n in enumerate(leaves): ang[n] = 2 * math.pi * (GAP / 2 + (1 - GAP) * (k + 0.5) / N) - math.pi / 2
for n in reversed(order):
    if n not in names: ang[n] = (ang[children[n][0]] + ang[children[n][-1]]) / 2

# --- SVG
R = 900; maxd = max(depth[n] for n in leaves); sc = R / maxd
CX = CY = R + 360; W = 2 * CX
def xy(a, r): return CX + r * math.cos(a), CY + r * math.sin(a)
o = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{W + 60}" viewBox="0 0 {W} {W + 60}" '
     f'font-family="Helvetica, Arial, sans-serif">',
     f'<rect width="100%" height="100%" fill="white"/>']
lines = []
for n in order:
    if n == ROOT: continue
    p = parent[n]; c = COL.get(ntype[n], '#000')
    x1, y1 = xy(ang[n], depth[p] * sc); x2, y2 = xy(ang[n], depth[n] * sc)
    lines.append(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{c}"/>')
for n in order:
    if n in names or len(children[n]) < 1: continue
    a0, a1 = ang[children[n][0]], ang[children[n][-1]]
    r = depth[n] * sc; c = COL.get(ntype[n], '#000')
    if r < 0.5 or a1 - a0 < 1e-9: continue
    x0, y0 = xy(a0, r); x1, y1 = xy(a1, r)
    big = 1 if a1 - a0 > math.pi else 0
    lines.append(f'<path d="M{x0:.1f},{y0:.1f} A{r:.1f},{r:.1f} 0 {big} 1 {x1:.1f},{y1:.1f}" fill="none" stroke="{c}"/>')
o.append('<g stroke-width="0.8" stroke-linecap="round">' + "".join(lines) + '</g>')
# поддержка
dots = []
for n in order:
    if n == ROOT or n in names or nleaf[n] < 10: continue
    u = sup.get(frozenset((parent[n], n)))
    if u is not None and u >= 95:
        x, y = xy(ang[n], depth[n] * sc); dots.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.2"/>')
o.append('<g fill="#222">' + "".join(dots) + '</g>')
# кольцо типа + подписи
ring = []; labs = []; RR = R + 12
dA_ = 2 * math.pi * (1 - GAP) / N
for n in leaves:
    a = ang[n]; c = COL[ntype[n]]
    x0, y0 = xy(a - dA_ / 2, RR); x1, y1 = xy(a + dA_ / 2, RR)
    ring.append(f'<path d="M{x0:.1f},{y0:.1f} A{RR},{RR} 0 0 1 {x1:.1f},{y1:.1f}" stroke="{c}"/>')
    nm = names[n].split('|')[0].replace('_', ' ')
    deg = math.degrees(a); flip = 90 < (deg % 360) < 270
    x, y = xy(a, RR + 12)
    human = nm.startswith('Homo sapiens')
    rot = deg + 180 if flip else deg
    labs.append(f'<text x="{x:.1f}" y="{y:.1f}" transform="rotate({rot:.2f} {x:.1f} {y:.1f})" '
                f'text-anchor="{"end" if flip else "start"}" dominant-baseline="middle"'
                + (' font-size="9" font-weight="bold" fill="#000"' if human else '') + f'>{nm}</text>')
    if human:
        xh, yh = xy(a, depth[n] * sc)
        o.append(f'<circle cx="{xh:.1f}" cy="{yh:.1f}" r="5" fill="none" stroke="#000" stroke-width="1.5"/>')
o.append('<g stroke-width="14" fill="none">' + "".join(ring) + '</g>')
# кольцо групп: отрезки подряд идущих листьев одной группы
if TAX:
    GEN = {}
    for sp_, g in TAX.items(): GEN.setdefault(sp_.split()[0], g)
    def group_of(n):  # вид; если нет (имена вроде «Aulonocara sp. 'chitande…'») — по роду
        sp_ = names[n].split('|')[0].rsplit('_OX', 1)[0].replace('_', ' ')
        return TAX.get(sp_) or GEN.get(sp_.split()[0])
    grp = [group_of(n) for n in leaves]
    runs = []; k = 0
    while k < N:
        j = k
        while j + 1 < N and grp[j + 1] == grp[k]: j += 1
        runs.append((k, j, grp[k])); k = j + 1
    RG = RR + 95; gb = []; gl = []
    for k, j, g in runs:
        if g is None: continue
        a0 = ang[leaves[k]] - dA_ / 2; a1 = ang[leaves[j]] + dA_ / 2
        x0, y0 = xy(a0, RG); x1, y1 = xy(a1, RG)
        gb.append(f'<path d="M{x0:.1f},{y0:.1f} A{RG},{RG} 0 {1 if a1 - a0 > math.pi else 0} 1 {x1:.1f},{y1:.1f}" stroke="{GCOL[g]}"/>')
        if j - k + 1 >= MINRUN:
            a = (a0 + a1) / 2; deg = math.degrees(a); flip = 90 < (deg % 360) < 270
            x, y = xy(a, RG + 16); rot = deg + 180 if flip else deg
            fs = 20 if j - k + 1 >= 40 else 14 if j - k + 1 >= 15 else 9
            gl.append(f'<text x="{x:.1f}" y="{y:.1f}" transform="rotate({rot:.2f} {x:.1f} {y:.1f})" font-size="{fs}" '
                      f'text-anchor="{"end" if flip else "start"}" dominant-baseline="middle">{g} ({j - k + 1})</text>')
    o.append('<g stroke-width="18" fill="none">' + "".join(gb) + '</g>')
    o.append('<g fill="#222">' + "".join(gl) + '</g>')
    nog = sum(g is None for g in grp)
    if nog: print(f"без группы: {nog} листьев")
o.append('<g font-size="3.2" fill="#444">' + "".join(labs) + '</g>')
# корневая поддержка OX1R|OX2R
rs = ROOT_SUP
# легенда и шкала
n1 = sum(ntype[n] == 'OX1R' for n in leaves); n2 = sum(ntype[n] == 'OX2R' for n in leaves)
lg = [f'<text x="30" y="50" font-size="30" font-weight="bold">{title}</text>',
      f'<text x="30" y="85" font-size="18" fill="#555">{N} листьев, корень {"между OX1R и OX2R" if PARALOG else "по средней точке"} (NPFFR удалены); '
      f'разделение OX1R | OX2R: UFBoot {rs:.0f}</text>' if rs is not None else '',
      f'<rect x="30" y="105" width="28" height="14" fill="{COL["OX1R"]}"/><text x="66" y="118" font-size="18">OX1R ({n1})</text>',
      f'<rect x="30" y="130" width="28" height="14" fill="{COL["OX2R"]}"/><text x="66" y="143" font-size="18">OX2R ({n2})</text>',
      f'<circle cx="44" cy="162" r="4" fill="#222"/><text x="66" y="168" font-size="18">UFBoot ≥ 95 (клады ≥ 10 листьев)</text>',
      f'<circle cx="44" cy="187" r="7" fill="none" stroke="#000" stroke-width="1.5"/><text x="66" y="193" font-size="18">Homo sapiens</text>']
bar = 0.2; bx, by = 30, W + 20
lg.append(f'<line x1="{bx}" y1="{by}" x2="{bx + bar * sc:.1f}" y2="{by}" stroke="#000" stroke-width="2"/>'
          f'<text x="{bx + bar * sc + 10:.1f}" y="{by + 6}" font-size="18">{bar} замен на сайт</text>')
o += lg
o.append('</svg>')
open(out, 'w').write("\n".join(o))
print(f"{out}: {N} листьев (OX1R {n1}, OX2R {n2}); корень: UFBoot {rs}")
