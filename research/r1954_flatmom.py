# -*- coding: utf-8 -*-
import json,sys
from math import comb
sys.stdout.reconfigure(encoding='utf-8')
rows=[]
def add(tag,n,d,k,G,EX,ratio,M):
    R={}; Em=None
    for j in range(0,6):
        lhs=sum(comb(s,j)*v for s,v in M.items() if s>=j)
        bnd=comb(k,j)**2/comb(n,j)
        R[j]=lhs/bnd
    Em=sum(s*v for s,v in M.items())/sum(M.values())
    rows.append(dict(tag=tag,n=n,d=d,k=k,G=G,EX=EX,ratio=ratio,R={str(j):R[j] for j in R},
                     sumM=sum(M.values()),Em=Em,mu=k*k/n,dshift=Em-(k*k/n)))
for fn in ('logs/r1934_olap_hq.json','logs/r1936_kernel.json','logs/r1939_kernel.json'):
    for r in json.load(open(fn)):
        if r.get('d',4)>4: continue
        add('simple',r['n'],r['d'],r['k'],r['G'],r['EX'],r['ratio'],{int(s):v for s,v in r['M'].items()})
for r in json.load(open('logs/r1945_prof.json')):
    add('simple',r['n'],r['d'],r['k'],r['G'],r['EX'],r['ratio'],{int(s):v[1] for s,v in r['prof'].items()})
for r in json.load(open('logs/r1937b_cm_olap.json')):
    add('cm',r['n'],r['d'],r['k'],r['G'],r['EX'],r['ratio'],{int(s):v for s,v in r['M'].items()})
rows.sort(key=lambda x:(x['tag'],x['d'],x['n']))
print('%-6s %2s %3s %3s %9s | %8s | R0      R1      R2      R3      R4      R5   | Em-mu')
for r in rows:
    R=r['R']
    print('%-6s %2d %3d %3d %9.2f | %8.5f | %s | %+.3f'%(r['tag'],r['d'],r['n'],r['k'],r['EX'],r['ratio'],
        ' '.join('%.5f'%R[str(j)] for j in range(6)),r['dshift']))
json.dump(rows,open('logs/r1954_flatmom.json','w'))
print('saved',len(rows))
