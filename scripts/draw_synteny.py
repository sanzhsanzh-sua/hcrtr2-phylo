#!/usr/bin/env python3
"""Схема синтении OX1R/OX2R: человек vs кошачья акула (Scyliorhinus canicula). 2026-12-01.
Использование: draw_synteny.py out.svg
Порядок генов, без масштаба. Стрелка = направление гена (+/−).
Источники:
  человек — NCBI Gene esummary, GRCh38 (06_blast/human_h1_strand.json chr1:31.15–31.80 Мб,
            06_blast/human_h2_strand.json chr6:53.05–56.20 Мб); SACK1B = FAM83B (алиас NCBI);
  акула   — 00_raw/genomes/Scyliorhinus_canicula_GCF_902713615.2.gff (белок-кодирующие; LOC… подписаны по description,
            «uncharacterized» пропущены); ψOX1R — остаток орексинового рецептора по tblastn (06_blast/
            Scyliorhinus_canicula_ox1r_pseudo_region.fa, NC_052146.1:109 395 800–109 412 688, +; см. CLAUDE.md)."""
import sys

OX1, OX2, PSI, ONO = '#d1495b', '#2e86ab', '#d1495b', '#e0a526'
# (имя, цепь, роль) роль: ox1/ox2/psi/ono(онолог TINAG/TINAGL1) / '' ; ортологи связываются по имени в верхнем регистре
P1_H = [('NKAIN1', '-'), ('SNRNP40', '-'), ('ZCCHC17', '+'), ('FABP3', '-'), ('SERINC2', '+'), ('TINAGL1', '+'),
        ('HCRTR1', '+'), ('PEF1', '-'), ('COL16A1', '-'), ('ADGRB2', '-'), ('SPOCD1', '-')]
P1_S = [[('snrnp40', '+'), ('mfsd2ab', '+'), ('fbxo39-like', '-'), ('cd276-like', '+'), ('ψOX1R', '+'), ('pef1', '-'),
         ('ywhab-like', '-'), ('znf706', '-')],
        [('col16a1', '-'), ('trit1', '-'), ('col9a2', '-'), ('smap2-like', '+'), ('rims3', '-'), ('nfyc', '+'),
         ('kcnq4', '+'), ('tinagl1', '+')]]
P1_S_LAB = ['NC_052146.1: 109,0–109,6 Мб', 'NC_052146.1: 162,7–165,6 Мб']
P2_H = [('ELOVL5', '-'), ('GCLC', '-'), ('KLHL31', '-'), ('LRRC1', '+'), ('MLIP', '+'), ('TINAG', '+'),
        ('SACK1B', '+'), ('HCRTR2', '+'), ('GFRAL', '+'), ('HMGCLL1', '-'), ('BMP5', '-'), ('COL21A1', '-')]
P2_S = [[('elovl5', '-'), ('gclc', '-'), ('eloal', '+'), ('rpl11-like', '-'), ('lrrc1', '+'), ('mlip', '+'),
         ('fam83b', '+'), ('hcrtr2', '+'), ('gfral', '+'), ('hmgcll1', '-'), ('bmp5', '-')]]
P2_S_LAB = ['NC_052151.1: 172,1–174,7 Мб']
ALIAS = {'FAM83B': 'SACK1B'}
ROLE = {'HCRTR1': 'ox1', 'ψOX1R': 'psi', 'HCRTR2': 'ox2', 'TINAG': 'ono', 'TINAGL1': 'ono'}

W, GW, GH, STEP, X0 = 1280, 56, 20, 67, 140
out = []
def T(x, y, s, size=12, anchor='middle', style='', fill='#222', weight='normal'):
    out.append(f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" text-anchor="{anchor}" fill="{fill}" '
               f'font-weight="{weight}" {style}>{s}</text>')

def key(n): n = n.upper(); return ALIAS.get(n, n)

def arrow(x, y, strand, role):
    h = GH / 2; tip = 10
    if strand == '+': pts = [(x, y - h), (x + GW - tip, y - h), (x + GW, y), (x + GW - tip, y + h), (x, y + h)]
    else: pts = [(x + GW, y - h), (x + tip, y - h), (x, y), (x + tip, y + h), (x + GW, y + h)]
    fill = {'ox1': OX1, 'ox2': OX2, 'psi': '#fff', 'ono': ONO}.get(role, '#c9c9c9')
    stroke = {'psi': PSI}.get(role, '#555')
    dash = ' stroke-dasharray="4 2.5" stroke-width="2"' if role == 'psi' else ' stroke-width="0.8"'
    out.append(f'<polygon points="{" ".join(f"{a:.1f},{b:.1f}" for a, b in pts)}" fill="{fill}" stroke="{stroke}"{dash}/>')

def row(blocks, y, labels, species):
    """рисует ряд; возвращает {ключ: (x_центр, роль)}"""
    pos = {}; x = X0
    T(X0 - 16, y + 4, species, 13, 'end', 'font-style="italic"' if ' ' in species else '', weight='bold')
    for bi, blk in enumerate(blocks):
        x_start = x
        x_end = x + len(blk) * STEP - (STEP - GW)
        out.append(f'<line x1="{x_start - 8}" y1="{y}" x2="{x_end + 8}" y2="{y}" stroke="#888" stroke-width="2"/>')
        for n, st in blk:
            role = ROLE.get(n.upper(), ROLE.get(n, ''))
            arrow(x, y, st, role)
            linked = key(n)
            pos[linked] = (x + GW / 2, role)
            ital = 'font-style="italic"'
            col = {'ox1': OX1, 'psi': OX1, 'ox2': OX2}.get(role, '#222')
            pos[linked] = (x + GW / 2, role, n, col)
            x += STEP
        if labels: T((x_start + x_end) / 2, y + 44, labels[bi], 10.5, fill='#666')
        if bi < len(blocks) - 1:  # разрыв
            bx = x - STEP + GW + (STEP + 14) / 2
            for dx in (-4, 4):
                out.append(f'<line x1="{bx + dx - 4}" y1="{y + 9}" x2="{bx + dx + 4}" y2="{y - 9}" stroke="#555" stroke-width="1.6"/>')
            x += 14 + 26
    return pos

def labels_for(pos, y, below):
    for k, (cx, role, n, col) in pos.items():
        T(cx, y + (GH / 2 + 15 if below else -GH / 2 - 7), n, 10.5, style='font-style="italic"', fill=col,
          weight='bold' if role in ('ox1', 'ox2', 'psi') else 'normal')

def panel(y, title, sub, hum, sh, sh_lab, hum_lab):
    T(24, y, title, 16, 'start', weight='bold'); T(24, y + 19, sub, 12, 'start', fill='#555')
    yh, ys = y + 70, y + 190
    ph = row([hum], yh, None, 'Человек')
    T(X0 + (len(hum) * STEP - (STEP - GW)) / 2, yh - 34, hum_lab, 10.5, fill='#666')
    ps = row(sh, ys, sh_lab, 'S. canicula')
    # связи ортологов
    links = []
    for k, (cx, role, n, col) in ph.items():
        if k in ps:
            links.append((cx, ps[k][0], role))
    for x1, x2, role in links:
        c = {'ox2': OX2, 'ono': ONO}.get(role, '#9a9a9a')
        out.append(f'<polygon points="{x1 - GW / 2 + 3:.1f},{yh + GH / 2 + 22} {x1 + GW / 2 - 3:.1f},{yh + GH / 2 + 22} '
                   f'{x2 + GW / 2 - 3:.1f},{ys - GH / 2 - 22} {x2 - GW / 2 + 3:.1f},{ys - GH / 2 - 22}" fill="{c}" opacity="0.28"/>')
    # HCRTR1 ↔ ψOX1R: пунктир (ортология по синтении)
    if 'HCRTR1' in ph and 'ΨOX1R' in ps:
        x1, x2 = ph['HCRTR1'][0], ps['ΨOX1R'][0]
        out.append(f'<line x1="{x1}" y1="{yh + GH / 2 + 22}" x2="{x2}" y2="{ys - GH / 2 - 22}" stroke="{OX1}" '
                   f'stroke-width="2.2" stroke-dasharray="6 4"/>')
    labels_for(ph, yh, below=True); labels_for(ps, ys, below=False)

out.append(f'<rect width="{W}" height="660" fill="#fff"/>')
T(24, 30, 'Синтения орексиновых рецепторов: человек и кошачья акула (Scyliorhinus canicula)', 18, 'start', weight='bold')
T(24, 50, 'порядок генов без масштаба; стрелка — направление гена; полосы — ортологи; разрыв // — далёкие участки той же хромосомы',
  12, 'start', fill='#555')
panel(92, 'A. Окружение OX1R (HCRTR1)',
      'У акулы на месте HCRTR1, вплотную к pef1, лежит псевдоген ψOX1R (3 экзона, 2 стоп-кодона, сдвиг рамки); блок с tinagl1–col16a1 перенесён',
      P1_H, P1_S, P1_S_LAB, 'chr1p35: 31,18–31,82 Мб')
panel(372, 'B. Окружение OX2R (HCRTR2)',
      'Порядок bmp5–hmgcll1–gfral–hcrtr2–fam83b–mlip–lrrc1–gclc–elovl5 сохранён; у акулы это единственный рабочий орексиновый рецептор',
      P2_H, P2_S, P2_S_LAB, 'chr6p12: 53,27–56,39 Мб')
# легенда
ly = 632; lx = 24
for fill, stroke, dash, lab in [(OX1, '#555', '', 'OX1R (HCRTR1)'), ('#fff', OX1, ' stroke-dasharray="4 2.5" stroke-width="2"', 'ψOX1R — псевдоген'),
                                (OX2, '#555', '', 'OX2R (HCRTR2)'), (ONO, '#555', '', 'TINAG / TINAGL1 — онологи 2R (P1 и P2 — паралогон)'),
                                ('#c9c9c9', '#555', '', 'прочие гены')]:
    out.append(f'<rect x="{lx}" y="{ly - 9}" width="26" height="13" fill="{fill}" stroke="{stroke}"{dash}/>')
    T(lx + 32, ly + 2, lab, 12, 'start'); lx += 40 + len(lab) * 6.6
T(24, 652, 'Те же остатки OX1R у pef1 найдены у Stegostoma tigrinum и Carcharodon carcharias (06_blast/synteny_all.txt, CLAUDE.md).',
  11, 'start', fill='#666')

svg = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="660" viewBox="0 0 {W} 660" '
       f'font-family="Helvetica, Arial, sans-serif">\n' + '\n'.join(o for o in out if 'font-size="1"' not in o) + '\n</svg>\n')
open(sys.argv[1], 'w').write(svg)
print('записано', sys.argv[1])
