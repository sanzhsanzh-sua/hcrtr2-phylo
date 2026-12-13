#!/usr/bin/env python3
# Вариант r10 (2026-12-10): ML = 05_root/og_r10.treefile (10 стартов, logL −27812.94); деревья с ограничениями — 5 стартов (--runs 5); выход 05_root/r10_*.
"""AU-тест гипотез на наборе с ближней аутгруппой (05_root/og.trim.fasta, scripts/root_chordate_og.sh). 2026-12-07.
Ограничения (-g) → лучшие деревья при каждом → iqtree -z … -au (RELL 10000), модель как у 05_root/og.iqtree.
  H1_paralog_root : (OG, (OX1R, OX2R))                      — удвоение до хрящевых; корень между паралогами
  H2_root_chondr  : (OG, (OX2R хрящевых, (OX1R, OX2R костных))) — удвоение после ответвления хрящевых
  H3_root_tetOX1R : (OG, (OX1R четвероногих, (OX1R рыб и акул, OX2R))) — гипотеза Cai et al. 2018 (три рецептора)
  ML              : дерево без ограничений
Выход: 05_root/au.* ; сводка в stdout."""
import os, re, subprocess
os.chdir(os.path.expanduser('~/projects/hcrtr2-phylo'))
names = re.findall(r'[(,]([^(),:]+):', open('05_root/og.treefile').read())  # имена как их переписал IQ-TREE
model = re.search(r'Best-fit model according to BIC: (\S+)', open('05_root/og.iqtree').read()).group(1)
OG = [n for n in names if n.startswith('OG_')]
OX1 = [n for n in names if '_OX1R_' in n]; OX2 = [n for n in names if '_OX2R_' in n]
CHONDR = ('iformes', )  # отряды хрящевых определяем по списку ниже
chondr_orders = {'Chimaeriformes', 'Hexanchiformes', 'Pristiophoriformes', 'Squaliformes', 'Rajiformes', 'Torpediniformes',
                 'Rhinopristiformes', 'Myliobatiformes', 'Heterodontiformes', 'Orectolobiformes', 'Lamniformes',
                 'Carcharhiniformes'}
tet_orders_ox1 = None
ch = lambda n: n.rsplit('_', 1)[-1] in chondr_orders
OX2c = [n for n in OX2 if ch(n)]; OX2b = [n for n in OX2 if not ch(n)]
fish_ox1 = [n for n in OX1 if ch(n) or n.rsplit('_', 1)[-1] in {'Polypteriformes', 'Acipenseriformes', 'Amiiformes',
                                                                 'Semionotiformes', 'Lepisosteiformes'}]
tet_ox1 = [n for n in OX1 if n not in fish_ox1 and 'Coelacanth' not in n]
assert len(OX1) + len(OX2) + len(OG) == len(names), (len(OX1), len(OX2), len(OG), len(names))
print('OX1R', len(OX1), '(рыбы и акулы', len(fish_ox1), ', четвероногие', len(tet_ox1), ') OX2R', len(OX2), '(хрящевые', len(OX2c), ') OG', len(OG))
c = lambda L: '(' + ','.join(L) + ')'
cons = {
    'H1_paralog_root': f"({c(OG)},({c(OX1)},{c(OX2)}));",
    'H2_root_chondr': f"({c(OG)},({c(OX2c)},({c(OX1)},{c(OX2b)})));",
    'H3_Cai_three_receptors': f"({c(OG)},({c(tet_ox1)},({c(fish_ox1)},{c(OX2)})));",
}
trees = []
for k, t in cons.items():
    open(f'05_root/r10_au_{k}.constr', 'w').write(t)
    subprocess.run(['iqtree', '-s', '05_root/og.trim.fasta', '-m', model, '-g', f'05_root/r10_au_{k}.constr', '-T', '16',
                    '--seed', '1', '--runs', '5', '--prefix', f'05_root/r10_au_{k}', '--redo', '--quiet'], check=True)
    trees.append((k, open(f'05_root/r10_au_{k}.treefile').read().strip()))
trees.append(('ML', open('05_root/og_r10.treefile').read().strip()))
open('05_root/r10_au_input.nwk', 'w').write('\n'.join(t for _, t in trees) + '\n')
subprocess.run(['iqtree', '-s', '05_root/og.trim.fasta', '-m', model, '-z', '05_root/r10_au_input.nwk', '-n', '0', '-zb', '10000',
                '-au', '-T', '16', '--prefix', '05_root/r10_au', '--redo', '--quiet'], check=True)
txt = open('05_root/r10_au.iqtree').read()
blk = txt[txt.find('Tree      logL'):].split('\n\n')[0]
print('модель', model); print(blk)
for i, (k, _) in enumerate(trees, 1): print(i, k)
