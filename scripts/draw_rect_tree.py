#!/usr/bin/env python3
"""Прямоугольное дерево в стиле MEGA (филограмма, поддержка у узлов, шкала, скобки групп). 2026-12-01.
Использование:
  draw_rect_tree.py tree.contree out.svg [заголовок] [--big] [--prune NPFFR] [--minsup 50] [--model "JTT+G4"]
    --big     крупное дерево: мелкий шрифт и шаг строки, скобки групп по таксономии
              (01_clean/species_taxonomy.tsv, группы как в draw_tree.py), отдельно для OX1R и OX2R;
    --prune S удалить листья, в имени которых есть S (напр. NPFFR — аутгруппа садится внутрь OX1R, LBA);
    --minsup  показывать UFBoot ≥ этого значения (по умолчанию 50, для --big 80);
    --supidx  номер числа в метке узла (treefile «SH/UF» → 1; по умолчанию последнее);
    --sup2 T  поддержка старых узлов из дерева T (v4); узлы, появившиеся с ψOX1R, — своя поддержка, красным;
    --orders  дерево из reduce_tree.py (имена Вид_ТИП_Отряд): отряд подписан серым, скобки «тип · группа»;
    --outgroup P  корень по аутгруппе: ветка, отделяющая листья с префиксом P (напр. OG_), — вместо paralog root;
    --newick  записать укоренённое дерево (без удалённых листьев) с этими поддержками — для MEGA.
Корень — на середину ветки, отделяющей все OX1R (без псевдогенов) от остальных (paralog root);
  если так не выходит (v5: ψ внутри OX1R акул) — ветки «OX1R + ψOX1R | OX2R».
Подписи: вид курсивом + тип; ψOX1R — остатки OX1R акул. Поддержка = UFBoot (последнее число метки узла).
Ветки длиннее CAP обрезаются знаком // с подписью настоящей длины."""
import re, sys
from html import escape
sys.setrecursionlimit(100000)

args = sys.argv[1:]
def opt(name, default=None, flag=False):
    if name not in args: return default
    k = args.index(name)
    if flag: args.pop(k); return True
    v = args[k + 1]; del args[k:k + 2]; return v
BIG = opt('--big', False, True)
ORD = opt('--orders', False, True)   # имена Вид_ТИП_Отряд (reduce_tree.py): отряд серым, скобки «тип · группа»
PRUNE = opt('--prune')
MINSUP = float(opt('--minsup', 80 if BIG else 50))
MODEL = opt('--model', 'JTT+G4')
SUPIDX = int(opt('--supidx', -1))   # какое число метки узла брать как UFBoot (treefile: SH/UF → 1)
SUP2 = opt('--sup2')
OGP = opt('--outgroup')            # префикс листьев аутгруппы (корень по аутгруппе)
NWK = opt('--newick')               # записать укоренённое дерево с теми же поддержками (для MEGA)                # поддержка старых узлов из другого дерева (напр. v4 без ψ); новые узлы с ψ — своя, красным
fn, out = args[0], args[1]
title = args[2] if len(args) > 2 else ''
OX1, OX2, PSI = '#c0392b', '#1f6f9f', '#c0392b'
CH = {'Amblyraja', 'Callorhinchus', 'Carcharodon', 'Hemitrygon', 'Heterodontus', 'Leucoraja', 'Narcine',
      'Pristiophorus', 'Rhincodon', 'Scyliorhinus', 'Stegostoma', 'Chiloscyllium', 'Hemiscyllium', 'Hypanus',
      'Mobula', 'Mustelus', 'Pristis'}
GROUPS = [('Mammalia', 'Млекопитающие'), ('Aves', 'Птицы'), ('Crocodylia', 'Крокодилы'), ('Testudines', 'Черепахи'),
          ('Lepidosauria', 'Чешуйчатые'), ('Amphibia', 'Амфибии'), ('Coelacanthiformes', 'Целакант'),
          ('Dipnomorpha', 'Двоякодышащие'), ('Teleostei', 'Костистые рыбы'), ('Actinopterygii', 'Др. лучепёрые'),
          ('Chondrichthyes', 'Хрящевые рыбы'), ('Cyclostomata', 'Круглоротые')]

# --- разбор Newick в неориентированный граф
s = open(fn).read().strip().rstrip(';'); i = 0
adj = {}; lab = {}; nid = [0]
def new(l=''):
    k = nid[0]; nid[0] += 1; adj[k] = {}; lab[k] = l; return k
def node():
    global i
    me = new(); kids = []
    if s[i] == '(':
        i += 1
        while True:
            kids.append(node())
            if s[i] == ',': i += 1; continue
            if s[i] == ')': i += 1; break
    m = re.match(r"([^:,();]*)(?::([0-9.eE-]+))?", s[i:]); i += m.end()
    lab[me] = m.group(1)
    for c, ln in kids: adj[me][c] = ln; adj[c][me] = ln
    return me, float(m.group(2) or 0)
root0, _ = node()

# --- удаление листьев (+ слияние узлов степени 2, кроме исходного корня)
if PRUNE:
    LEAF0 = {k for k in adj if len(adj[k]) == 1 and k != root0}
    for k in [k for k in LEAF0 if PRUNE in lab[k]]:
        p = next(iter(adj[k])); del adj[p][k]; del adj[k]
        while p != root0 and p not in LEAF0 and len(adj[p]) == 1:  # повисший внутренний узел
            q = next(iter(adj[p])); del adj[q][p]; del adj[p]; p = q
        if p != root0 and p not in LEAF0 and len(adj[p]) == 2:  # проходной узел — слить ветки
            u, v = adj[p]; L = adj[p][u] + adj[p][v]
            del adj[u][p]; del adj[v][p]; del adj[p]
            adj[u][v] = adj[v][u] = L
    while len(adj[root0]) == 1:  # исходный корень стоял среди удалённых листьев — перенести на соседа
        q = next(iter(adj[root0])); del adj[q][root0]; del adj[root0]; root0 = q

leaves = [k for k in adj if len(adj[k]) == 1 and k != root0]
is_ox1 = lambda k: 'OX1R' in lab[k] and 'OX1Rpseudo' not in lab[k] and 'psiOX1R' not in lab[k]
OX1SET = {k for k in leaves if is_ox1(k)}

def side(a, b):  # листья по сторону b от ребра a-b
    st, seen, res = [b], {a, b}, set()
    while st:
        x = st.pop()
        if len(adj[x]) == 1 and x != root0: res.add(x)
        for y in adj[x]:
            if y not in seen: seen.add(y); st.append(y)
    return res
edge = next(((a, b) for a in adj for b in adj[a] if side(a, b) == OX1SET), None)
if OGP:
    OGSET = {k for k in leaves if lab[k].startswith(OGP)}
    edge = next(((a, b) for a in adj for b in adj[a] if side(a, b) == OGSET), None)
    if edge is None: sys.exit('аутгруппа не монофилетична')
    print('корень: по аутгруппе', len(OGSET), 'листа')
if edge is None:  # v5: ψOX1R сидят внутри OX1R акул → корень на ветке «OX1R + ψOX1R | OX2R»
    OX1SET = {k for k in leaves if 'OX1R' in lab[k]}
    edge = next(((a, b) for a in adj for b in adj[a] if side(a, b) == OX1SET), None)
    if edge: print('корень: OX1R вместе с ψOX1R | OX2R')
if edge is None: sys.exit('OX1R не монофилетичен — paralog root невозможен')
a, b = edge; L = adj[a][b]
R = new('')
del adj[a][b]; del adj[b][a]
adj[R][a] = adj[a][R] = L / 2; adj[R][b] = adj[b][R] = L / 2

def build(x, par):
    kids = [build(y, x) for y in adj[x] if y != par]
    n = {'k': x, 'ch': kids, 'len': adj[x][par] if par is not None else 0, 'lab': lab[x]}
    while len(n['ch']) == 1 and n is not None:  # унарный узел (исходный корень степени 2) — схлопнуть
        c = n['ch'][0]; c['len'] += n['len']; n = c
    return n
T = build(R, None)
def nleaves(n):
    if 'nl' not in n: n['nl'] = 1 if not n['ch'] else sum(nleaves(c) for c in n['ch'])
    return n['nl']
def ladder(n):
    for c in n['ch']: ladder(c)
    n['ch'].sort(key=nleaves)
ladder(T)
orig_sup = {}
# метка узла исходного дерева относится к кладе «ниже» в исходной ориентации
def orig(x, par):
    res = frozenset([lab[x]]) if (len(adj[x]) == 1 and x not in (R, root0)) else frozenset()
    for y in list(adj[x]):
        if y == par: continue
        if y == R:  # пройти сквозь новый корень
            for z in adj[R]:
                if z != x: res |= orig(z, R)
            continue
        res |= orig(y, x)
    if lab[x] and len(adj[x]) > 1 and x != R:
        nums = lab[x].split('/')
        if nums and nums[0]: orig_sup[res] = float(nums[SUPIDX] if len(nums) > abs(SUPIDX) - (SUPIDX < 0) else nums[-1])
    return res
ALL = frozenset(lab[k] for k in leaves)
orig(root0, None)
def leaf_names(n): return [n['lab']] if not n['ch'] else [x for c in n['ch'] for x in leaf_names(c)]
PSIL = frozenset(x for x in ALL if 'OX1Rpseudo' in x or 'psiOX1R' in x)
SUP2D = {}
if SUP2:
    t2 = open(SUP2).read().strip().rstrip(';'); j = 0
    def nd2():
        global j
        ch = []
        if t2[j] == '(':
            j += 1
            while True:
                ch.append(nd2())
                if t2[j] == ',': j += 1; continue
                if t2[j] == ')': j += 1; break
        m = re.match(r"([^:,();]*)(?::([0-9.eE-]+))?", t2[j:]); j += m.end()
        if not ch: return frozenset([m.group(1)])
        ls = frozenset().union(*ch)
        if m.group(1): SUP2D[ls] = float(re.findall(r'[0-9.]+', m.group(1))[-1])
        return ls
    ALL2 = nd2()
    if PRUNE:
        ALL2 = frozenset(x for x in ALL2 if PRUNE not in x)
        SUP2D = {frozenset(x for x in k if PRUNE not in x): v for k, v in SUP2D.items()}
def sup_of(n):
    """(значение, новый_ли_узел)"""
    ls = frozenset(leaf_names(n))
    own = orig_sup.get(ls, orig_sup.get(ALL - ls))
    if ORD:  # поддержки уже собраны reduce_tree.py (v4 для старых узлов, v4p для узлов с ψ)
        return own, bool(ls & PSIL) and (ls <= PSIL or any(frozenset(leaf_names(c)) <= PSIL for c in n['ch']))
    if not SUP2: return own, False
    core = ls - PSIL
    new = not core or any(frozenset(leaf_names(c)) <= PSIL for c in n['ch'])
    if new: return own, True
    return SUP2D.get(core, SUP2D.get(ALL2 - core)), False

# --- таксономия (для --big)
TAX, GEN = {}, {}
if BIG or ORD:
    for l in open('01_clean/species_taxonomy.tsv'):
        if l.startswith(('#', 'species\t')) or '\t' not in l: continue
        sp_, lin = l.rstrip('\n').split('\t', 1)
        TAX[sp_] = next((r for k, r in GROUPS if re.search(r'\b' + k + r'\b', lin)), None)
    for sp_, g in TAX.items(): GEN.setdefault(sp_.split()[0], g)
def species(name): return re.split(r'_(?:psi)?OX', name.split('|')[0])[0].replace('_', ' ')
def taxg(name):
    sp_ = species(name); return TAX.get(sp_) or GEN.get(sp_.split()[0]) or '?'

# --- раскладка
if BIG: ROW, FS, SFS, LW, BRW = 9.0, 7.6, 5.8, 0.8, 6
elif ORD: ROW, FS, SFS, LW, BRW = 14, 10, 8, 1.1, 4
else:   ROW, FS, SFS, LW, BRW = 17, 11, 9.5, 1.3, 3
X0, Y0 = 30, 80 if BIG else 70
TREEW = 900 if BIG else 560
# порог обрезки длинных веток: 0.9 для малого; для большого — по распределению (99.5-й перцентиль глубины листа)
def all_nodes(n):
    yield n
    for c in n['ch']: yield from all_nodes(c)
CAP = 0.9
if BIG:
    bl = sorted(c['len'] for c in all_nodes(T))
    CAP = max(0.3, bl[int(len(bl) * 0.999)])
def depth(n, d=0):
    n['x'] = d
    for c in n['ch']: depth(c, d + min(c['len'], CAP))
depth(T)
order = []
def ys(n):
    if not n['ch']:
        n['y'] = Y0 + len(order) * ROW; order.append(n); return n['y']
    v = [ys(c) for c in n['ch']]; n['y'] = (min(v) + max(v)) / 2; return n['y']
ys(T)
maxd = max(n['x'] for n in order)
SC = TREEW / maxd
H = Y0 + len(order) * ROW + 60
LABW = 175 if BIG else 330 if ORD else 225
W = int(X0 + TREEW + LABW + (230 if BIG or ORD else 260))
o = [f'<rect width="{W}" height="{H:.0f}" fill="#fff"/>']
def X(d): return X0 + d * SC
def kind(name):
    if OGP and name.startswith(OGP): return 'og'
    if 'OX1Rpseudo' in name or 'psiOX1R' in name: return 'psi'
    if 'OX1R' in name: return 'ox1'
    sp = name.split('_')[0]
    return 'ox2ch' if sp in CH else 'ox2'
def col(name): return {'psi': PSI, 'ox1': OX1, 'og': '#777'}.get(kind(name), OX2)
lines, texts = [], []
def draw(n):
    for c in n['ch']:
        cx = X(n['x'] + min(c['len'], CAP))
        lines.append(f'M{X(n["x"]):.1f},{c["y"]:.1f}H{cx:.1f}')
        if c['len'] > CAP:
            mx = (X(n['x']) + cx) / 2; hh = ROW * 0.3
            for dx in (-2.5, 2.5):
                lines.append(f'M{mx + dx - 2:.1f},{c["y"] + hh:.1f}L{mx + dx + 2:.1f},{c["y"] - hh:.1f}')
            texts.append(f'<text x="{mx:.1f}" y="{c["y"] - 2.5:.1f}" font-size="{SFS}" text-anchor="middle" fill="#555">{c["len"]:.2f}</text>')
        draw(c)
    if n['ch']:
        lines.append(f'M{X(n["x"]):.1f},{n["ch"][0]["y"]:.1f}V{n["ch"][-1]["y"]:.1f}')
        sp, isnew = sup_of(n)
        rootkid = T['ch'][-1] if OGP else T['ch'][0]  # при корне по аутгруппе поддержку разреза ставим у ингруппы
        if sp is not None and sp >= MINSUP and n is not T and not (n in T['ch'] and n is not rootkid):  # разрез у корня — один раз
            texts.append(f'<text x="{X(n["x"]) - 1.5:.1f}" y="{n["y"] - 1.5:.1f}" font-size="{SFS}" text-anchor="end" fill="{OX1 if isnew else '#333'}" font-weight="{'bold' if isnew else 'normal'}">{sp:.0f}</text>')
    else:
        nm = n['lab'].split('|')[0]; parts = nm.split('_'); od = ''
        if OGP and nm.startswith(OGP):
            sp_ = ' '.join(parts[1:]).replace(' x ', ' × ')
            texts.append(f'<text x="{X(n["x"]) + 3:.1f}" y="{n["y"] + FS * 0.33:.1f}" font-size="{FS}"><tspan font-style="italic">{escape(sp_)}</tspan>'
                         f' <tspan fill="#777">{escape(n["lab"].split("|")[1]) if "|" in n["lab"] else ""}</tspan></text>')
            return
        if ORD:
            ti = next(j for j, x in enumerate(parts) if x in ('OX1R', 'OX2R', 'psiOX1R'))
            od = ' '.join(parts[ti + 1:]).replace('fam ', 'сем. '); parts = parts[:ti + 1]
        typ = parts[-1]; sp_ = ' '.join(parts[:-1])
        typ = 'ψOX1R' if typ in ('OX1Rpseudo', 'psiOX1R') else typ
        texts.append(f'<text x="{X(n["x"]) + 3:.1f}" y="{n["y"] + FS * 0.33:.1f}" font-size="{FS}"><tspan font-style="italic">{escape(sp_)}</tspan>'
                     f' <tspan fill="{col(nm)}" font-weight="{"bold" if kind(nm) == "psi" else "normal"}">{typ}</tspan>'
                     + (f' <tspan fill="#888">{escape(od)}</tspan>' if od else '') + '</text>')
draw(T)
lines.append(f'M{X0 - 12},{T["y"]:.1f}H{X0}')
o.append(f'<path d="{"".join(lines)}" stroke="#333" stroke-width="{LW}" fill="none"/>')
o += texts

# --- скобки групп (по последовательным листьям)
def grp(name):
    k = kind(name)
    if k == 'psi': return 'ψOX1R акул'
    if k == 'og': return 'Аутгруппа'
    t = 'OX1R' if k == 'ox1' else 'OX2R'
    if BIG or ORD: return f'{t} · {taxg(name)}'
    if k == 'ox1': return 'OX1R'
    return 'OX2R хрящевых' if k == 'ox2ch' else 'OX2R костных позвоночных'
runs = []
for n in order:
    g = grp(n['lab'])
    if runs and runs[-1][0] == g: runs[-1][2] = n['y']; runs[-1][3] += 1
    else: runs.append([g, n['y'], n['y'], 1])
BX = X(maxd) + LABW
for g, y1, y2, cnt in runs:
    c = OX1 if g.startswith(('OX1R', 'ψ')) else '#777' if g.startswith('Аутгруппа') else OX2
    o.append(f'<line x1="{BX}" y1="{y1 - ROW * 0.4:.1f}" x2="{BX}" y2="{y2 + ROW * 0.4:.1f}" stroke="{c}" stroke-width="{BRW}"/>')
    if ORD:
        o.append(f'<text x="{BX + 8}" y="{(y1 + y2) / 2 + 4:.1f}" font-size="{12.5 if cnt >= 5 else 10}" font-weight="bold" fill="{c}">{escape(g)} ({cnt})</text>')
    elif BIG:
        fs = 15 if cnt >= 40 else 11 if cnt >= 10 else 7.6
        o.append(f'<text x="{BX + 8}" y="{(y1 + y2) / 2 + fs * 0.35:.1f}" font-size="{fs}" font-weight="bold" fill="{c}">{escape(g)} ({cnt})</text>')
    else:
        o.append(f'<text x="{BX + 8}" y="{(y1 + y2) / 2 + 4:.1f}" font-size="12.5" font-weight="bold" fill="{c}">{escape(g)}</text>')
# шкала
sb = 0.1
o.append(f'<line x1="{X0}" y1="{H - 30:.0f}" x2="{X0 + sb * SC:.1f}" y2="{H - 30:.0f}" stroke="#333" stroke-width="1.5"/>')
o.append(f'<text x="{X0 + sb * SC / 2:.1f}" y="{H - 14:.0f}" font-size="11" text-anchor="middle">{sb}</text>')
TFS = 20 if BIG else 15
if title: o.append(f'<text x="{X0 - 12}" y="30" font-size="{TFS}" font-weight="bold">{escape(title)}</text>')
o.append(f'<text x="{X0 - 12}" y="{54 if BIG else 50}" font-size="{13 if BIG else 11}" fill="#555">ML, {escape(MODEL)} (IQ-TREE); у узлов — UFBoot ≥ {MINSUP:.0f}; '
         f'{"корень по аутгруппе" if OGP else "корень между OX1R и OX2R"}{"; " + PRUNE + " удалены" if PRUNE else ""}; // — укороченная ветка (настоящая длина подписана); {len(order)} листьев</text>')
svg = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H:.0f}" viewBox="0 0 {W} {H:.0f}" '
       f'font-family="Helvetica, Arial, sans-serif" role="img" aria-label="{escape(title)}">\n' + '\n'.join(o) + '\n</svg>\n')
open(out, 'w').write(svg)
if NWK:
    def nw(n):
        if not n['ch']: return f"{n['lab']}:{n['len']:.6f}"
        sp, _ = sup_of(n)
        return '(' + ','.join(nw(c) for c in n['ch']) + ')' + (f'{sp:.0f}' if sp is not None and n is not T else '') + (f":{n['len']:.6f}" if n is not T else '')
    open(NWK, 'w').write(nw(T) + ';\n'); print('Newick:', NWK); print('записано', out, len(order), 'листьев', f'CAP={CAP:.3f}', f'{W}x{H:.0f}')
