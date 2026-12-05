# -*- coding: utf-8 -*-
import json,os,collections
HERE=os.path.dirname(os.path.abspath(__file__))
d=json.load(open(os.path.join(HERE,'r1541a_stalls.json')))
st=d['random']+d['exhaustive']
print('total stalls',len(st))
Rs=collections.Counter(tuple(s['R']) for s in st)
print('distinct R:',len(Rs))
for k,v in Rs.items(): print('  R',k,'count',v)
# 结构：唯一非终端边的两个端点及其与终端的邻接
for s in st[:6]:
    print('n=%d m=%d E=%s'%(s['n'],s['m'],s['E']))
# 对每个 stall 检查：非终端边是否存在、图的连通性、terminal degrees
def analyze(s):
    E=[tuple(e) for e in s['E']]; n=s['n']
    nonterm=set(range(4,n))
    deg=collections.Counter()
    for a,b in E: deg[a]+=1; deg[b]+=1
    return {'deg':dict(sorted(deg.items())),'nonterm':sorted(nonterm)}
seen=set()
for s in st:
    a=analyze(s)
    key=(a['nonterm'][0] if a['nonterm'] else None, a['deg'].get(4),a['deg'].get(5))
    seen.add(key)
print('patterns (nonterm_start,deg4,deg5):',sorted(seen))
