#!/usr/bin/env python3
"""Разбор tblastn (scripts/blast_hcrtr1.sh): участки генома, похожие на орексиновые рецепторы.
Использование: blast_loci.py <вид>   (берёт 06_blast/<вид>.tblastn.tsv и 00_raw/genomes/<вид>_*.gff)
1. HSP группируются в участки: одна последовательность, разрыв < 100 т.п.н.
2. Для каждого участка и запроса счёт = сумма bitscore неперекрывающихся (по запросу) HSP.
   Тип участка — по лучшему запросу; Δ = лучший OX1R − лучший OX2R (>0 → похож на OX1R).
3. Ген из GFF, перекрывающий участок.
4. Синтения: положение генов-соседей HCRTR1 человека и все HSP между ними."""
import sys, glob, re
from collections import defaultdict

sp = sys.argv[1]
GAP = 100_000
NEIGH = ['FABP3', 'SERINC2', 'TINAGL1', 'PEF1', 'COL16A1', 'ADGRB2', 'SPOCD1', 'PTP4A2', 'KHDRBS1']

hsp = []
for l in open(f'06_blast/{sp}.tblastn.tsv'):
    q, s, pid, ln, mm, go, qs, qe, ss, se, ev, bs, ql = l.split('\t')
    s = s.split('|')[1] if s.startswith('ref|') else s  # makeblastdb -parse_seqids: ref|NC_x|
    hsp.append(dict(q=q, s=s, pid=float(pid), qs=int(qs), qe=int(qe), a=min(int(ss), int(se)), b=max(int(ss), int(se)),
                    ev=float(ev), bs=float(bs), ql=int(ql)))

# --- GFF: гены
genes = defaultdict(list); byname = defaultdict(list)
gff = glob.glob(f'00_raw/genomes/{sp}_*.gff')
if gff:
    for l in open(gff[0]):
        if l.startswith('#'): continue
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] != 'gene': continue
        m = re.search(r'(?:^|;)Name=([^;]+)', f[8]); nm = m.group(1) if m else '?'
        d = re.search(r'description=([^;]+)', f[8]); desc = d.group(1).replace('%2C', ',').replace('%20', ' ') if d else ''
        bt = re.search(r'gene_biotype=([^;]+)', f[8])
        g = (int(f[3]), int(f[4]), nm, desc, bt.group(1) if bt else '')
        genes[f[0]].append(g); byname[nm.upper()].append((f[0],) + g)

def overl(s, a, b):
    return [g for g in genes.get(s, []) if g[0] <= b and g[1] >= a and g[4] != 'lncRNA']

# --- участки
loci = []
for s in sorted({h['s'] for h in hsp}):
    hs = sorted((h for h in hsp if h['s'] == s), key=lambda h: h['a'])
    cur = [hs[0]]
    for h in hs[1:]:
        if h['a'] - max(x['b'] for x in cur) < GAP: cur.append(h)
        else: loci.append(cur); cur = [h]
    loci.append(cur)

def qscore(hs):
    """сумма bitscore по запросу, жадно без перекрытия по координатам запроса"""
    out = {}
    for q in {h['q'] for h in hs}:
        used = []; tot = 0
        for h in sorted((h for h in hs if h['q'] == q), key=lambda h: -h['bs']):
            if all(h['qe'] < u[0] or h['qs'] > u[1] for u in used):
                used.append((h['qs'], h['qe'])); tot += h['bs']
        cov = sum(e - b + 1 for b, e in used) / next(h['ql'] for h in hs if h['q'] == q)
        out[q] = (tot, cov)
    return out

rows = []
for hs in loci:
    sc = qscore(hs)
    b1 = max(((v[0], q) for q, v in sc.items() if q.startswith('OX1R')), default=(0, '-'))
    b2 = max(((v[0], q) for q, v in sc.items() if q.startswith('OX2R')), default=(0, '-'))
    best = max(sc, key=lambda q: sc[q][0])
    a, b = min(h['a'] for h in hs), max(h['b'] for h in hs)
    pid = max(h['pid'] for h in hs if h['q'] == best)
    g = overl(hs[0]['s'], a, b)
    rows.append((sc[best][0], hs[0]['s'], a, b, best, sc[best][1], pid, b1, b2, g))
rows.sort(reverse=True)

print(f"### {sp}: {len(hsp)} HSP, {len(rows)} участков")
print("счёт  посл.:начало-конец            лучший запрос    покр.  %ид  | OX1R лучш.        | OX2R лучш.        | Δ(1−2) | ген по GFF")
for r in rows[:15]:
    sc, s, a, b, best, cov, pid, b1, b2, g = r
    gs = '; '.join(f"{x[2]} ({x[3][:40]})" for x in g[:2]) or '— (межгенно)'
    print(f"{sc:6.0f} {s}:{a}-{b}  {best:15} {cov:5.0%} {pid:5.1f} | {b1[1]:13}{b1[0]:5.0f} | {b2[1]:13}{b2[0]:5.0f} | {b1[0] - b2[0]:+6.0f} | {gs}")
ox1like = [r for r in rows if r[7][0] > r[8][0]]
print(f"участков, где OX1R-запрос лучше OX2R: {len(ox1like)}" + (": " + ", ".join(f"{r[1]}:{r[2]} ({r[7][0]:.0f} vs {r[8][0]:.0f})" for r in ox1like[:10]) if ox1like else ""))

print("\nСинтения (гены-соседи HCRTR1 человека: ... TINAGL1 – HCRTR1 – PEF1 – COL16A1 ...):")
pos = []
for n in NEIGH:
    hits = byname.get(n.upper(), [])
    for h in hits[:2]:
        print(f"   {n:8} {h[0]}:{h[1]}-{h[2]}")
        pos.append((h[0], h[1], h[2], n))
    if not hits: print(f"   {n:8} не найден в аннотации")
# окно вокруг TINAGL1/PEF1
anchor = [p for p in pos if p[3] in ('TINAGL1', 'PEF1', 'SERINC2', 'COL16A1')]
if anchor:
    from collections import Counter
    chrom = Counter(p[0] for p in anchor).most_common(1)[0][0]
    a = min(p[1] for p in anchor if p[0] == chrom) - 50_000; b = max(p[2] for p in anchor if p[0] == chrom) + 50_000
    print(f"   окно {chrom}:{a}-{b} ({(b - a) / 1000:.0f} т.п.н.)")
    print("   гены в окне: " + ", ".join(g[2] for g in sorted(genes[chrom]) if g[0] <= b and g[1] >= a and g[4] == 'protein_coding'))
    inside = [h for h in hsp if h['s'] == chrom and h['a'] <= b and h['b'] >= a]
    print(f"   HSP орексиновых запросов в окне: {len(inside)}" +
          ("".join(f"\n      {h['q']} {h['s']}:{h['a']}-{h['b']} q{h['qs']}-{h['qe']} {h['pid']}% e={h['ev']:.0e} bits={h['bs']}" for h in sorted(inside, key=lambda h: -h['bs'])[:10])))
