#!/usr/bin/env python3
"""Сравнение деревьев семейства орексиновых рецепторов.
Использование: compare_trees.py имя1=tree1.nwk имя2=tree2.nwk ...
Листья сопоставляются по номеру NCBI (часть после '|', либо всё имя);
тип/вид берутся из заголовков 00_raw/hcrtr_family.fasta.
Для каждого дерева: состав, монофилия OX1R/OX2R (без NPFFR и посторонних белков),
где оказались посторонние белки, доля узлов с UFBoot >= 95.
Для каждой пары: общие листья, нормированное RF-расстояние, и сколько сильно
поддержанных (UFBoot >= 95) разрезов одного дерева противоречат другому."""
import re, sys, itertools

HDR = {}
import glob
for l in (l for f in ['00_raw/hcrtr_family.fasta'] + sorted(glob.glob('00_raw/ncbi_*/*.fasta')) for l in open(f)):
    if l.startswith('>'):
        acc, _, rest = l[1:].strip().partition(' ')
        m = re.search(r'\[([^][]*)\]$', rest); sp = m.group(1) if m else '?'
        t = rest.lower()
        typ = ('OX1R' if re.search(r'type 1|receptor 1\b', t) else 'OX2R' if re.search(r'type 2|receptor 2\b', t) else '?') \
            if re.search(r'orexin|hypocretin', t) else 'НЕ_РЕЦЕПТОР'
        HDR[acc] = (typ, sp, re.sub(r'\s*\[[^]]*\]$', '', rest))

def key(lab): return lab.split('|')[-1]
def info(lab):
    if 'NPFFR' in lab: return ('NPFFR', lab, lab)
    return HDR.get(key(lab), ('?', '?', '?'))

def parse(fn):
    s = open(fn).read().strip().rstrip(';'); i = 0
    def node():
        nonlocal i
        ch = []
        if s[i] == '(':
            i += 1
            while True:
                ch.append(node())
                if s[i] == ',': i += 1; continue
                if s[i] == ')': i += 1; break
        m = re.match(r"([^:,();]*)(?::([0-9.eE-]+))?", s[i:]); i += m.end()
        return {'ch': ch, 'lab': m.group(1), 'len': float(m.group(2) or 0)}
    return node()

def leaves(n): return [n['lab']] if not n['ch'] else sum((leaves(c) for c in n['ch']), [])
def ufboot(lab):
    nums = re.findall(r'[0-9.]+', lab or '')
    return float(nums[-1]) if nums else None

trees = {}
for arg in sys.argv[1:]:
    name, fn = arg.split('=', 1)
    t = parse(fn)
    labs = leaves(t)
    idx = {key(l): k for k, l in enumerate(labs)}
    splits = []  # (bitmask over leaves, ufboot, branch length)
    def walk(n):
        if not n['ch']: return 1 << idx[key(n['lab'])]
        m = 0
        for c in n['ch']: m |= walk(c)
        splits.append((m, ufboot(n['lab']), n['len'])); return m
    walk(t)
    tips = {}
    def tw(n):
        if not n['ch']: tips[key(n['lab'])] = n['len']
        for c in n['ch']: tw(c)
    tw(t)
    trees[name] = dict(labs=labs, keys=[key(l) for l in labs], splits=splits, tips=tips)

def bits(keys, sel): return sum(1 << k for k, x in enumerate(keys) if sel(x))

print("=" * 80)
for name, T in trees.items():
    keys, labs = T['keys'], T['labs']
    full = (1 << len(keys)) - 1
    typ = {k: info(l)[0] for k, l in zip(keys, labs)}
    from collections import Counter
    c = Counter(typ.values())
    print(f"\n### {name}: {len(keys)} листьев — " + ", ".join(f"{k} {v}" for k, v in sorted(c.items())))
    ing = bits(keys, lambda k: typ[k] in ('OX1R', 'OX2R'))
    for tp in ('OX1R', 'OX2R'):
        tgt = bits(keys, lambda k: typ[k] == tp)
        hit = [(m, u, ln) for m, u, ln in T['splits'] if (m & ing) == tgt or ((full ^ m) & ing) == tgt]
        if hit:
            print(f"  {tp}: монофилетичен (среди орексиновых), UFBoot {hit[0][1]}, ветка {hit[0][2]:.3f}")
        else:
            # самый большой чистый разрез
            best = max((bin(m & tgt).count('1') for m, u, ln in T['splits'] if (m & ing) and (m & ing) & ~tgt == 0), default=0)
            print(f"  {tp}: НЕ монофилетичен; крупнейшая чистая клада {best} из {bin(tgt).count('1')}")
    odd = [k for k in keys if typ[k] in ('НЕ_РЕЦЕПТОР', '?')]
    if odd:
        print(f"  посторонние ({len(odd)}):")
        for k in odd:
            # ближайшая клада, где лист сидит: минимальный разрез, содержащий его и хоть один рецептор
            bit = 1 << keys.index(k)
            sis = min((m for m, u, ln in T['splits'] if m & bit and m & ing), key=lambda m: bin(m).count('1'), default=0)
            sis_t = Counter(typ[keys[j]] for j in range(len(keys)) if sis >> j & 1 and keys[j] != k)
            print(f"    {k:16} {info(labs[keys.index(k)])[2][:45]:45} ветка {T['tips'][k]:.3f}  рядом: {dict(sis_t)}")
    sup = [u for m, u, ln in T['splits'] if u is not None]
    if sup:
        print(f"  узлов с поддержкой: {len(sup)}; UFBoot>=95: {sum(u >= 95 for u in sup) / len(sup):.1%}; медиана {sorted(sup)[len(sup)//2]:.0f}")

print("\n" + "=" * 80 + "\nПопарно (на общих листьях-рецепторах):")
for a, b in itertools.combinations(trees, 2):
    A, B = trees[a], trees[b]
    common = sorted(set(k for k, l in zip(A['keys'], A['labs']) if info(l)[0] in ('OX1R', 'OX2R'))
                    & set(B['keys']))
    pos = {k: n for n, k in enumerate(common)}
    full = (1 << len(common)) - 1
    def proj(T):
        out = {}
        for m, u, ln in T['splits']:
            p = 0
            for j, k in enumerate(T['keys']):
                if m >> j & 1 and k in pos: p |= 1 << pos[k]
            n1 = bin(p).count('1')
            if n1 < 2 or n1 > len(common) - 2: continue
            canon = min(p, full ^ p)
            out[canon] = max(out.get(canon, -1), u if u is not None else -1)
        return out
    SA, SB = proj(A), proj(B)
    rf = len(set(SA) ^ set(SB)); rfmax = len(SA) + len(SB)
    def conflicts(S1, S2):
        strong = [s for s, u in S1.items() if u >= 95]
        bad = 0
        for s in strong:
            if s in S2: continue
            # совместимость с каждым разрезом S2
            if any(not (s & t == 0 or s & t == s or s & t == t or (s | t) == full) for t in S2): bad += 1
        return len(strong), bad
    sa, ca = conflicts(SA, SB); sb, cb = conflicts(SB, SA)
    print(f"  {a} vs {b}: общих рецепторов {len(common)}; RF {rf}/{rfmax} = {rf / max(rfmax, 1):.3f}")
    print(f"     сильных разрезов (UFBoot>=95) {a}: {sa}, противоречат {b}: {ca} ({ca / max(sa, 1):.1%})")
    print(f"     сильных разрезов (UFBoot>=95) {b}: {sb}, противоречат {a}: {cb} ({cb / max(sb, 1):.1%})")
