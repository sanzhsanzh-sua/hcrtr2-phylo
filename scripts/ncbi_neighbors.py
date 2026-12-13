#!/usr/bin/env python3
"""Соседи гена по NCBI Gene (E-utilities): все гены той же хромосомы в окне ±W п.н. 2026-12-03.
Использование: ncbi_neighbors.py <GeneID> [окно_Мб=2] > out.tsv   (сохраняет и 06_blast/neighbors_<GeneID>.json)"""
import json, sys, time, urllib.request, urllib.parse
B = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
def get(u):
    for t in range(4):
        try: return json.load(urllib.request.urlopen(u, timeout=60))
        except Exception as e: err = e; time.sleep(2)
    raise err
gid = sys.argv[1]; W = float(sys.argv[2]) * 1e6 if len(sys.argv) > 2 else 2e6
g = get(B + f'esummary.fcgi?db=gene&retmode=json&id={gid}')['result'][gid]
gi = g['genomicinfo'][0]; acc = gi['chraccver']; pos = int(gi['chrstart']); org = g['organism']['scientificname']
chrom = g.get('chromosome') or ''
term = f'"{org}"[Organism] AND alive[prop]' + (f' AND "{chrom}"[Chromosome]' if chrom else '')
r = get(B + 'esearch.fcgi?db=gene&retmax=20000&retmode=json&term=' + urllib.parse.quote(term))['esearchresult']
ids = r['idlist']; rows = []
for i in range(0, len(ids), 400):
    s = get(B + 'esummary.fcgi?db=gene&retmode=json&id=' + ','.join(ids[i:i + 400]))['result']
    for u in s['uids']:
        x = s[u]; gx = (x.get('genomicinfo') or [{}])[0]
        if gx.get('chraccver') != acc: continue
        a, b = int(gx['chrstart']), int(gx['chrstop'])
        if abs(min(a, b) - pos) <= W: rows.append((min(a, b), max(a, b), '+' if b > a else '-', x['name'], x['description']))
    time.sleep(0.35)
rows.sort()
json.dump(dict(gene=gid, org=org, acc=acc, pos=pos, rows=rows), open(f'06_blast/neighbors_{gid}.json', 'w'), ensure_ascii=False)
print(f'# {org} {acc} хр.{chrom} поз. {pos}; генов в хромосоме {len(ids)}, в окне ±{W/1e6:g} Мб: {len(rows)}')
for a, b, st, n, d in rows:
    print(f'{a/1e6:9.3f}\t{st}\t{n}\t{d}' + ('\t◀◀' if str(a) == str(pos) or (a <= pos <= b) else ''))
