#!/usr/bin/env python3
"""Перенести метки узлов из дерева-источника на дерево-цель по совпадению разрезов (неукоренённо). 2026-12-02.
Использование: label_splits.py target.nwk source.nwk out.nwk
Узлы цели, разреза которых нет в источнике, остаются без метки."""
import re, sys
sys.setrecursionlimit(100000)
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
        return {'lab': m.group(1), 'len': m.group(2), 'ch': ch}
    return node()
def leafset(n):
    n['ls'] = frozenset([n['lab']]) if not n['ch'] else frozenset().union(*[leafset(c) for c in n['ch']])
    return n['ls']
tgt, src = parse(sys.argv[1]), parse(sys.argv[2])
A = leafset(tgt); assert leafset(src) == A, 'разные наборы листьев'
key = lambda S: min(S, A - S, key=lambda x: sorted(x))
lab = {}
def coll(n):
    if n['ch']:
        if n['lab']: lab[key(n['ls'])] = n['lab']
        for c in n['ch']: coll(c)
coll(src)
hit = miss = 0
def nw(n, top=False):
    global hit, miss
    if not n['ch']: return n['lab'] + (f":{n['len']}" if n['len'] else '')
    l = ''
    if not top:
        l = lab.get(key(n['ls']), '')
        if l: hit += 1
        else: miss += 1
    return '(' + ','.join(nw(c) for c in n['ch']) + ')' + l + (f":{n['len']}" if n['len'] and not top else '')
open(sys.argv[3], 'w').write(nw(tgt, True) + ';\n')
print(f'{sys.argv[3]}: метки перенесены {hit}, нет в источнике {miss}')
