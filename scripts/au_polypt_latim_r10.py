#!/usr/bin/env python3
# Вариант r10 (2026-12-10): ML = 05_root/og_r10.treefile (10 стартов, logL −27812.94); деревья с ограничениями — 5 стартов (--runs 5); выход 05_root/r10_*.
"""AU-тест положения многопёров и латимерии внутри OX1R (ограничение 2 статьи). 2026-12-09.
Набор и модель как у 05_root/og.* (scripts/root_chordate_og.sh): 164 посл., 503 кол., JTT+R6.
OX1R костных: A = лучепёрые (Erpetoichthys, Polyodon, Amia, Lepisosteus), L = латимерия, T = четвероногие.
  ML          : дерево без ограничений (на og: (Erp,Polyodon), латимерия — сестра A+T)
  P_species   : многопёр — сестра остальным лучепёрым: {Polyodon, Amia, Lepisosteus} — клада
  L_species   : латимерия + четвероногие (Sarcopterygii): {L, T} — клада
  L_actino    : латимерия + лучепёрые: {L, A} — клада
  SPECIES     : P_species + L_species (полностью как филогения видов)
Ограничения многофуркационные (-g), остальное свободно. Выход: 05_root/r10_aupl_*.*, 05_root/r10_aupl.iqtree."""
import os, re, subprocess
os.chdir(os.path.expanduser('~/projects/hcrtr2-phylo'))
names = re.findall(r'[(,]([^(),:]+):', open('05_root/og.treefile').read())
model = re.search(r'Best-fit model according to BIC: (\S+)', open('05_root/og.iqtree').read()).group(1)
OX1 = [n for n in names if '_OX1R_' in n]
ERP = [n for n in OX1 if n.endswith('_Polypteriformes')]
ACTI = [n for n in OX1 if n.rsplit('_', 1)[-1] in {'Acipenseriformes', 'Amiiformes', 'Semionotiformes', 'Lepisosteiformes'}]
LAT = [n for n in OX1 if 'Coelacanth' in n]
TET = [n for n in OX1 if n.rsplit('_', 1)[-1] in {
    'Artiodactyla', 'Carnivora', 'Pilosa', 'Chiroptera', 'Cingulata', 'Afrosoricida', 'Macroscelidea', 'Perissodactyla',
    'Dermoptera', 'Primates', 'Lagomorpha', 'Proboscidea', 'Pholidota', 'Rodentia', 'Monotremata', 'Tubulidentata',
    'Eulipotyphla', 'Sirenia', 'Scandentia', 'Caudata', 'Anura', 'Gymnophiona'}]
A = ERP + ACTI
REST = [n for n in names if n not in A + LAT + TET]
assert len(ERP) == 1 and len(ACTI) == 3 and len(LAT) == 1 and len(TET) == 20, (ERP, ACTI, LAT, len(TET))
print('модель', model, '| A', A, '| L', LAT, '| T', len(TET), '| остальные', len(REST))
c = lambda L: '(' + ','.join(L) + ')'
cons = {
    'P_species': f"({','.join(REST + LAT + TET + ERP)},{c(ACTI)});",
    'L_species': f"({','.join(REST + A)},{c(LAT + TET)});",
    'L_actino':  f"({','.join(REST + TET)},{c(LAT + A)});",
    'SPECIES':   f"({','.join(REST)},({ERP[0]},{c(ACTI)}),{c(LAT + TET)});",
}
trees = [('ML', open('05_root/og_r10.treefile').read().strip())]
for k, t in cons.items():
    open(f'05_root/r10_aupl_{k}.constr', 'w').write(t)
    subprocess.run(['iqtree', '-s', '05_root/og.trim.fasta', '-m', model, '-g', f'05_root/r10_aupl_{k}.constr', '-T', '16',
                    '--seed', '1', '--runs', '5', '--prefix', f'05_root/r10_aupl_{k}', '--redo', '--quiet'], check=True)
    trees.append((k, open(f'05_root/r10_aupl_{k}.treefile').read().strip()))
open('05_root/r10_aupl_input.nwk', 'w').write('\n'.join(t for _, t in trees) + '\n')  # не aupl.trees: префикс IQ-TREE его затрёт
subprocess.run(['iqtree', '-s', '05_root/og.trim.fasta', '-m', model, '-z', '05_root/r10_aupl_input.nwk', '-n', '0',
                '-zb', '10000', '-au', '-T', '16', '--prefix', '05_root/r10_aupl', '--redo', '--quiet'], check=True)
txt = open('05_root/r10_aupl.iqtree').read()
print(txt[txt.find('Tree      logL'):].split('\n\n')[0])
for i, (k, _) in enumerate(trees, 1): print(i, k)
