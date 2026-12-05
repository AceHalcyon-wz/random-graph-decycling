# -*- coding: utf-8 -*-
"""Test candidate bijections (A,B) -> (N,E) for class pairs (a,b),(a,c),(b,c) -> (n,e)."""
import sys
from collections import Counter, defaultdict
sys.path.insert(0, r'D:\Users\15272\Desktop\AI4MATH\research\r2313')
from matching_cert import finfo

HOST = {
 'K4': ([(i,j) for i in range(4) for j in range(i+1,4)],4),
 'K5': ([(i,j) for i in range(5) for j in range(i+1,5)],5),
 'C5': ([(0,1),(1,2),(2,3),(3,4),(4,0)],5),
 'Q3': ([(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)],8),
}
pairs=[('a','b'),('a','c'),('b','c')]
for name,(H,nv) in HOST.items():
    info={}
    for m in range(1<<len(H)):
        f=finfo(m,H,nv)
        if f is not None: info[m]=f
    forest=sorted(info)
    src=[(A,B) for A in forest for B in forest if (info[A][0],info[B][0]) in pairs]
    stats=Counter(); bad_union=0; good=0; imgs=defaultdict(list)
    for (A,B) in src:
        U=A|B; I=A&B; X=A^B
        cu=info[U][0] if U in info else 'cycle'
        ci=info[I][0] if I in info else 'cycle'
        cx=info[X][0] if X in info else 'cycle'
        stats[(cu,ci,cx)]+=1
        if cu=='e' and ci=='n':
            good+=1; imgs[(I,U)].append((A,B))
    inj=all(len(v)==1 for v in imgs.values())
    print(name,'sources',len(src),'union=e&inter=n',good,'injective',inj,'imgs',len(imgs),flush=True)
    for k,v in stats.most_common(6): print('   ',k,v,flush=True)
