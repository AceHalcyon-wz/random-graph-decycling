# -*- coding: utf-8 -*-
import sys,itertools
sys.stdout.reconfigure(encoding='utf-8')
exec(open(r'D:/Users/15272/Desktop/AI4MATH/research/r2041_simple_exact.py',encoding='utf-8').read().split("if __name__")[0])
gs=gen_regular(4,3)
print('G',len(gs))
print('adj0',[format(a,'04b') for a in gs[0]])
n,d,k=4,3,3
adj=gs[0]
for A in itertools.combinations(range(n),k):
    m=0
    for v in A: m|=1<<v
    e=0
    for v in A: e+=(adj[v]&m).bit_count()
    print(A,'mask',format(m,'04b'),'e',e,'e//2',e//2,'k',k)
