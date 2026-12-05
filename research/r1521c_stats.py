# -*- coding: utf-8 -*-
"""R1521a 数据的正确统计：fwd 度分布、Delta 恒等式复核（Delta=0 <-> nSI-nneg=-cPP）。"""
import json, os, collections

HERE = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(os.path.join(HERE, 'r1521a_middle.json'), encoding='utf-8'))
inst = d['instances']

# type_hist 键形如 'S|I|3,1'
fwd_hist = collections.Counter()
delta_ok = delta_bad = 0
pp_tot = 0
bad = []
for r in inst:
    th = r['type_hist']
    def cnt(tA, tB):
        return sum(v for k, v in th.items() if k.split('|')[0] == tA and k.split('|')[1] == tB)
    cSI = cnt('S', 'I')
    cT1T2, cPT1, cPT2, cPP = cnt('T1', 'T2'), cnt('P', 'T1'), cnt('P', 'T2'), cnt('P', 'P')
    delta = cSI - cT1T2 - cPT1 - cPT2
    pp_tot += cPP
    if delta == 0:
        delta_ok += 1
    else:
        delta_bad += 1
        bad.append((r['n'], r['m'], cSI, cT1T2, cPT1, cPT2, cPP, delta))
    # 前向度：从 fwd_target_hist 看不出个数；但 A1_bad 计的是 len(cross)!=2 或 mids!=1
# 重算前向度分布需要重新枚举，这里只用 r1521a 里的 A1_bad 与实例细节
print('instances', len(inst))
print('Delta==0:', delta_ok, ' Delta!=0:', delta_bad, bad[:6])
print('cPP total', pp_tot)
print('sum nSI', sum(r['nSI'] for r in inst), 'sum nneg', sum(r['nneg'] for r in inst))
print('sum_pred total', sum(r['sum_pred'] for r in inst))
print('A4', d['agg']['A4'])
print('A1_bad', d['agg']['A1_bad'], 'A2_bad', d['agg']['A2_bad'])