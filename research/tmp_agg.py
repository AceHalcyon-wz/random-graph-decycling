# -*- coding: utf-8 -*-
import json, os
H = os.path.join(os.getcwd(), 'research')
def load(p): return json.load(open(os.path.join(H, p), encoding='utf-8'))
a = load('r1534a_structured.json')
A = a['A']
print('r1534a A n=', len(A), 'anybad', sum(1 for r in A if r['anybad']), 'stall', sum(1 for r in A if r['stall']))
for r in A:
    if r['anybad']:
        print('  anybad J=%s res=%s E=%s' % (r['J'], r['res'], r['E']))
print('r1534a B:')
for b in a['B']:
    print('  n=%d R=%s factor=%s nonneg=%s' % (b['n'], b['R'], b['factor'], b['nonneg']))
print()
b5 = load('r1535b_base.json')
print('r1535b part3:')
for r in b5['part3']:
    print('  %-14s R=%s' % (r['name'], r['R']))
    print('        factor=%s allpos=%s' % (r['factor'], r['allpos']))
print()
b6 = load('r1536b_base_rules.json')
for k, v in b6['rules'].items():
    print('rule %-22s tried=%d ok=%d' % (k, v['tried'], v['ok']))
print()
a6 = load('r1536a_support.json')
print('r1536a invariant', a6['invariant'], 'rows', len(a6['table']), 'allpos_all', all(r['allpos'] for r in a6['table']))
for row in a6['table']:
    if not row['allpos']:
        print('  NEGSUPPORT', row['support'], row['R'])
