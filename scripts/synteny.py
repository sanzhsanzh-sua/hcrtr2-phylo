#!/usr/bin/env python3
"""Синтения орексиновых рецепторов: в каком окружении сидит ген вида — HCRTR1-типа или HCRTR2-типа.
Использование: synteny.py <вид> [<вид> ...]   (00_raw/genomes/<вид>_*.gff, 06_blast/<вид>.tblastn.tsv)
Окружения у человека (NCBI Gene, 06_blast/human_hcrtr{1,2}_neighbors.tsv):
  P1 chr1p35:  ... FABP3 SERINC2 TINAGL1 [HCRTR1] PEF1 COL16A1 ADGRB2 ...
  P2 chr6p12:  ... MLIP TINAG [HCRTR2] GFRAL HMGCLL1 BMP5 COL21A1 ...
  (TINAG/TINAGL1 — пара онологов 2R, т.е. P1 и P2 — паралогон от общего предкового участка.)
Для каждого вида:
 1. гены орексиновых рецепторов по аннотации (description ~ orexin/hypocretin) и сильные участки tblastn;
 2. для P1 и P2: где лежат гены-соседи (хромосома, число якорей), упорядоченный список
    белок-кодирующих генов в окне вокруг якорей, отметка орексиновых генов и HSP в окне."""
import sys, glob, re
from collections import defaultdict, Counter

def human(fn, hcrt):
    out = [l.split('\t')[1].strip() for l in open(fn) if not l.startswith('#')]
    return [g for g in out if not g.startswith('LOC') and g != hcrt]
P = {'P1 (HCRTR1-тип, chr1p35)': human('06_blast/human_hcrtr1_neighbors.tsv', 'HCRTR1'),
     'P2 (HCRTR2-тип, chr6p12)': human('06_blast/human_hcrtr2_neighbors.tsv', 'HCRTR2')}
FLANK = 300_000

for sp in sys.argv[1:]:
    gff = glob.glob(f'00_raw/genomes/{sp}_*.gff')[0]
    genes = defaultdict(list); byname = defaultdict(list); prot2gene = {}
    for l in open(gff):
        if l.startswith('#'): continue
        f = l.rstrip('\n').split('\t')
        if len(f) < 9: continue
        if f[2] == 'gene':
            a = f[8]
            nm = (re.search(r'(?:^|;)Name=([^;]+)', a) or re.search(r'gene=([^;]+)', a))
            nm = nm.group(1) if nm else '?'
            d = re.search(r'description=([^;]+)', a); desc = re.sub(r'%2C', ',', d.group(1)).replace('%20', ' ') if d else ''
            bt = re.search(r'gene_biotype=([^;]+)', a); bt = bt.group(1) if bt else ''
            g = dict(s=f[0], a=int(f[3]), b=int(f[4]), n=nm, d=desc, bt=bt, st=f[6])
            genes[f[0]].append(g); byname[nm.upper()].append(g)
        elif f[2] == 'CDS':
            m = re.search(r'protein_id=([^;]+)', f[8]); gn = re.search(r'gene=([^;]+)', f[8])
            if m and gn: prot2gene[m.group(1)] = gn.group(1)
    for s in genes: genes[s].sort(key=lambda g: g['a'])
    hsp = []
    for l in open(f'06_blast/{sp}.tblastn.tsv'):
        q, s, pid, ln, mm, go, qs, qe, ss, se, ev, bs, ql = l.split('\t')
        s = s.split('|')[1] if s.startswith('ref|') else s
        hsp.append(dict(q=q, s=s, a=min(int(ss), int(se)), b=max(int(ss), int(se)), bs=float(bs), pid=float(pid)))

    print(f"\n{'#' * 90}\n### {sp}  ({gff.split('/')[-1]})")
    ox = [g for s in genes for g in genes[s] if re.search(r'orexin|hypocretin', g['d'], re.I)]
    print("Гены орексиновых рецепторов в аннотации:")
    for g in ox: print(f"   {g['n']:14} {g['s']}:{g['a']}-{g['b']} ({g['st']})  {g['d']}")
    if not ox: print("   нет")

    def label(g):
        tag = ' ◀◀ ОРЕКСИН' if re.search(r'orexin|hypocretin', g['d'], re.I) else ''
        h = [x for x in hsp if x['s'] == g['s'] and x['a'] <= g['b'] and x['b'] >= g['a']]
        if h and not tag: tag = f" (HSP орекс.: {max(x['bs'] for x in h):.0f} бит)"
        return g['n'] + tag

    for pname, names in P.items():
        found = [(n, g) for n in names for g in byname.get(n.upper(), [])]
        print(f"\n  {pname}: якорей найдено {len({n for n, g in found})}/{len(names)}")
        cnt = Counter(g['s'] for n, g in found)
        for s, c in cnt.most_common(3):
            print(f"     {s}: {c} — " + ", ".join(f"{n}@{g['a'] / 1e6:.2f}" for n, g in sorted(found, key=lambda x: x[1]['a']) if g['s'] == s))
        if not cnt: continue
        s = cnt.most_common(1)[0][0]
        pos = sorted(g['a'] for n, g in found if g['s'] == s)
        # самый плотный кластер якорей (разрыв < 2 Мб)
        cl, cur = [], [pos[0]]
        for p in pos[1:]:
            if p - cur[-1] < 2_000_000: cur.append(p)
            else: cl.append(cur); cur = [p]
        cl.append(cur); best = max(cl, key=len)
        a, b = best[0] - FLANK, best[-1] + FLANK
        win = [g for g in genes[s] if g['b'] >= a and g['a'] <= b and g['bt'] == 'protein_coding']
        print(f"     окно {s}:{a / 1e6:.2f}–{b / 1e6:.2f} Мб, белок-кодирующих генов {len(win)}:")
        print("       " + " – ".join(label(g) for g in win))
        inwin = [x for x in hsp if x['s'] == s and x['a'] <= b and x['b'] >= a]
        if inwin:
            byq = defaultdict(float)
            for x in inwin: byq[x['q']] = max(byq[x['q']], x['bs'])
            print(f"     HSP орексиновых запросов в окне: {len(inwin)}; лучший bitscore по запросам: "
                  + ", ".join(f"{q} {v:.0f}" for q, v in sorted(byq.items(), key=lambda t: -t[1])[:4]))
        else:
            print("     HSP орексиновых запросов в окне: 0")
