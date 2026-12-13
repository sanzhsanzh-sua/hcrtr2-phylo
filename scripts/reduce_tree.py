#!/usr/bin/env python3
"""Сокращённое дерево для MEGA: по одному представителю на (тип рецептора × отряд). 2026-12-02.
Использование: reduce_tree.py in_MEGA.nwk aln.fasta full.fasta out_prefix
  in_MEGA.nwk — укоренённое дерево с поддержками (04_tree/family_clean_v4p_MEGA.nwk);
  на выходе: out_prefix.nwk, out_prefix.fasta (выравнивание), out_prefix_full.fasta (полные белки), out_prefix.map.tsv.
Отряд — из линии NCBI (01_clean/species_taxonomy.tsv): первый таксон на -formes или из списка отрядов
  млекопитающих/рептилий/амфибий; у Percomorpha incertae sedis — семейство (помечено «?»).
Представитель: модельный вид, если есть в группе (Homo, Mus, Gallus, Danio, Xenopus, Latimeria…), иначе лист с самой
  короткой концевой веткой (меньше шанс ошибки аннотации); известные ошибки (Apteryx rowi, Athene) не берутся.
ψOX1R акул оставлены все. Топология и длины — из исходного дерева (удаление листьев, слияние проходных узлов);
поддержка узла = поддержка общего предка оставшихся листьев в исходном дереве (UFBoot v4 / ψ-узлы v4p).
Новые имена: Вид_ТИП_Отряд (без accession) — соответствие в .map.tsv."""
import re, sys
from collections import defaultdict
sys.setrecursionlimit(100000)
fn, faln, ffull, outp = sys.argv[1:5]

ORD = set('''Primates Rodentia Carnivora Chiroptera Artiodactyla Perissodactyla Eulipotyphla Lagomorpha Didelphimorphia
Diprotodontia Monotremata Afrosoricida Proboscidea Sirenia Pholidota Cingulata Pilosa Scandentia Dermoptera Macroscelidea
Tubulidentata Hyracoidea Dasyuromorphia Peramelemorphia Microbiotheria Testudines Crocodylia Squamata Rhynchocephalia
Anura Caudata Gymnophiona'''.split())
MODEL = ['Homo_sapiens', 'Mus_musculus', 'Gallus_gallus', 'Danio_rerio', 'Xenopus_tropicalis', 'Latimeria_chalumnae',
         'Bos_taurus', 'Canis_lupus', 'Ornithorhynchus_anatinus', 'Monodelphis_domestica', 'Taeniopygia_guttata',
         'Anolis_carolinensis', 'Chrysemys_picta', 'Oryzias_latipes', 'Lepisosteus_oculatus', 'Scyliorhinus_canicula',
         'Callorhinchus_milii', 'Pleurodeles_waltl', 'Alligator_mississippiensis', 'Salmo_salar', 'Takifugu_rubripes']
BAD = ['Apteryx_rowi', 'Athene_cunicularia']

tax = {}
for r in open('01_clean/species_taxonomy.tsv'):
    if r.startswith('#') or r.startswith('species\t'): continue
    f = r.rstrip('\n').split('\t'); tax[f[0]] = f[1] if len(f) > 1 else ''
def species(k):
    w = k.split('|')[0].rsplit('_', 1)[0].split('_')
    for i in range(len(w), 0, -1):
        if ' '.join(w[:i]) in tax: return ' '.join(w[:i])
    return next((s for s in tax if s.split()[0] == w[0]), None)
def order(k):
    s = species(k)
    if not s: return '?'
    lin = [x.strip() for x in tax[s].split(';')]
    for x in lin:
        if x in ORD or x.endswith('formes'): return x
    return '?' + lin[-2]
def rtype(k): return 'psiOX1R' if 'OX1Rpseudo' in k else ('OX1R' if '_OX1R' in k else 'OX2R')

# --- разбор укоренённого Newick
s = open(fn).read().strip().rstrip(';'); i = 0
def node():
    global i
    kids = []
    if s[i] == '(':
        i += 1
        while True:
            kids.append(node())
            if s[i] == ',': i += 1; continue
            if s[i] == ')': i += 1; break
    m = re.match(r"([^:,();]*)(?::([0-9.eE-]+))?", s[i:]); i += m.end()
    return {'lab': m.group(1), 'len': float(m.group(2) or 0), 'ch': kids}
T = node()
def leaves(n): return [n] if not n['ch'] else [x for c in n['ch'] for x in leaves(c)]
L = leaves(T)

# --- выбор представителей
grp = defaultdict(list)
for n in L: grp[(rtype(n['lab']), order(n['lab']))].append(n)
keep = {}
for (ty, od), ns in grp.items():
    if ty == 'psiOX1R':
        for n in ns: keep[n['lab']] = (ty, od)
        continue
    good = [n for n in ns if not any(n['lab'].startswith(b) for b in BAD)] or ns
    mod = [n for m in MODEL for n in good if n['lab'].startswith(m + '_')]
    rep = mod[0] if mod else min(good, key=lambda n: n['len'])
    keep[rep['lab']] = (ty, od)

# --- обрезка: удалить листья, схлопнуть проходные узлы (метка остаётся у нижнего узла = общего предка)
def prune(n):
    if not n['ch']: return n if n['lab'] in keep else None
    n['ch'] = [c for c in (prune(c) for c in n['ch']) if c]
    if not n['ch']: return None
    if len(n['ch']) == 1:
        c = n['ch'][0]; c['len'] += n['len']; return c
    return n
T = prune(T); T['len'] = 0

newname = {}
for k, (ty, od) in keep.items():
    sp = species(k) or k.split('|')[0]
    base = f"{sp.replace(' ', '_')}_{ty}_{od.replace('?', 'fam_')}"
    if ty == 'psiOX1R': base = k.split('|')[0].replace('_OX1Rpseudo', '') + '_psiOX1R_' + od
    newname[k] = base
assert len(set(newname.values())) == len(newname)

def nw(n):
    if not n['ch']: return f"{newname[n['lab']]}:{n['len']:.6f}"
    return '(' + ','.join(nw(c) for c in n['ch']) + ')' + n['lab'] + f":{n['len']:.6f}"
open(outp + '.nwk', 'w').write(nw(T)[:-len(':0.000000')] + ';\n')

def rd(f):
    d = {}; k = None
    for l in open(f):
        l = l.strip()
        if l.startswith('>'): k = l[1:].split()[0]; d[k] = ''
        elif k: d[k] += l
    return d
order_out = [n['lab'] for n in leaves(T)]
for src, dst in [(faln, outp + '.fasta'), (ffull, outp + '_full.fasta')]:
    d = rd(src)
    with open(dst, 'w') as f:
        for k in order_out: f.write(f'>{newname[k]}\n' + '\n'.join(d[k][j:j + 60] for j in range(0, len(d[k]), 60)) + '\n')
with open(outp + '.map.tsv', 'w') as f:
    f.write('# новое_имя\tисходный_лист\tтип\tотряд\tлистьев_в_группе\n')
    for k in order_out:
        ty, od = keep[k]; f.write(f'{newname[k]}\t{k}\t{ty}\t{od}\t{len(grp[(ty, od)])}\n')
print(f'{outp}.nwk: {len(order_out)} листьев из {len(L)} (групп тип×отряд: {len(grp)})')
