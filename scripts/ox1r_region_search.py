#!/usr/bin/env python3
"""Поиск OX1R в его синтенном участке (pef1 / tinagl1) без скачивания генома. 2026-12-07.
Для каждого вида: NCBI Gene → координаты pef1 и tinagl1 → efetch участка ±W вокруг них → tblastn запросов
06_blast/queries_ox1r_region.fasta (OX1R человек/латимерия/Pleurodeles/Ambystoma/Carcharhinus/Lepisosteus/Polypterus
+ OX2R человек/курица/данио/Xenopus). Участки: 06_blast/regions/<Вид>_<acc>_<start>-<stop>.fa, HSP: 06_blast/regions/<Вид>.tsv.
Использование: ox1r_region_search.py [окно_т.п.н.=300] "Вид 1" "Вид 2" ...  → сводка в stdout."""
import json, os, subprocess, sys, time, urllib.parse, urllib.request
B = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
os.chdir(os.path.expanduser('~/projects/hcrtr2-phylo'))
args = sys.argv[1:]
W = int(args.pop(0)) * 1000 if args and args[0].isdigit() else 300_000
Q = '06_blast/queries_ox1r_region.fasta'
os.makedirs('06_blast/regions', exist_ok=True)
def get(u, js=True):
    for t in range(5):
        try:
            r = urllib.request.urlopen(u, timeout=120).read(); time.sleep(0.4)
            return json.loads(r) if js else r.decode()
        except Exception as e: err = e; time.sleep(3)
    raise err
def genes(sp, syms):
    term = f'"{sp}"[orgn] AND alive[prop] AND (' + ' OR '.join(f'{s}[sym]' for s in syms) + ')'
    ids = get(B + 'esearch.fcgi?db=gene&retmode=json&term=' + urllib.parse.quote(term))['esearchresult']['idlist']
    if not ids: return []
    s = get(B + 'esummary.fcgi?db=gene&retmode=json&id=' + ','.join(ids))['result']; out = []
    for i in ids:
        for gi in s[i].get('genomicinfo') or []:
            a, b = sorted((int(gi['chrstart']), int(gi['chrstop'])))
            out.append((s[i]['name'].lower(), gi['chraccver'], a, b))
    return out
for sp in args:
    g = genes(sp, ['pef1', 'tinagl1'])
    if not g: print(f'## {sp}: pef1/tinagl1 не найдены в NCBI Gene'); continue
    # окна ±W вокруг каждого якоря; перекрывающиеся окна одной хромосомы сливаются
    win = []
    for n, acc, a, b in sorted(g, key=lambda x: (x[1], x[2])):
        if win and win[-1][0] == acc and a - W <= win[-1][3] + W:
            win[-1][1].append((n, a, b)); win[-1][3] = max(win[-1][3], b)
        else: win.append([acc, [(n, a, b)], a, b])
    hsps = []
    for acc, lst, a0, b0 in win:
        lo = max(1, a0 - W); hi = b0 + W
        fn = f'06_blast/regions/{sp.replace(" ", "_")}_{acc}_{lo}-{hi}.fa'
        if not os.path.exists(fn):
            open(fn, 'w').write(get(B + f'efetch.fcgi?db=nuccore&id={acc}&seq_start={lo}&seq_stop={hi}&rettype=fasta', js=False))
        out = subprocess.run(['tblastn', '-query', Q, '-subject', fn, '-evalue', '1e-3', '-outfmt',
                              '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore'],
                             capture_output=True, text=True).stdout
        for l in out.splitlines():
            f = l.split('\t'); hsps.append((acc, lo, f))
        anchors = ', '.join(f'{n} {a/1e6:.3f}' for n, a, _ in lst)
        print(f'## {sp} {acc}: якоря {anchors} Мб; участок {lo/1e6:.3f}–{hi/1e6:.3f} Мб')
    with open(f'06_blast/regions/{sp.replace(" ", "_")}.tsv', 'w') as o:
        for acc, lo, f in hsps: o.write(acc + '\t' + str(lo) + '\t' + '\t'.join(f) + '\n')
    # сводка: локусы (HSP ближе 20 т.п.н.), лучший OX1R- и OX2R-запрос
    loci = []
    for acc, lo, f in sorted(hsps, key=lambda x: (x[0], int(x[2][6]))):
        pos = lo + min(int(f[6]), int(f[7]))
        if loci and loci[-1]['acc'] == acc and pos - loci[-1]['end'] < 20000:
            L = loci[-1]; L['end'] = max(L['end'], pos)
        else:
            L = dict(acc=acc, start=pos, end=pos, best={}); loci.append(L)
        t = f[0][:4]; L['best'].setdefault(t, {}); L['best'][t][f[0]] = L['best'][t].get(f[0], 0) + float(f[9])
    if not loci: print('   HSP (e ≤ 1e-3) нет')
    for L in loci:
        b1 = max(L['best'].get('OX1R', {'-': 0}).items(), key=lambda x: x[1])
        b2 = max(L['best'].get('OX2R', {'-': 0}).items(), key=lambda x: x[1])
        print(f'   {L["acc"]} {L["start"]/1e6:.3f}–{L["end"]/1e6:.3f} Мб: сумма бит лучшего OX1R {b1[0]} {b1[1]:.0f}, OX2R {b2[0]} {b2[1]:.0f}')
