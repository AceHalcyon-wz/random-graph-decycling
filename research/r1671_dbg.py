import sys
sys.path.insert(0,'research')
sys.stdout.reconfigure(encoding='utf-8')
from r1671_exactR import cross_count, cnt_deg
from itertools import product
from math import comb
from collections import defaultdict
d,n,m=4,6,2
ncols=n-m
start=tuple([ncols]+[0]*d)
print('start',start,'len',len(start))
cur={start:1}
for step in range(m):
    nxt=defaultdict(int)
    for st,mult in cur.items():
        for t in product(*[range(0,min(st[k],d)+1) for k in range(d+1)]):
            if sum(t)!=d: continue
            w=1
            for k in range(d+1): w*=comb(st[k],t[k])
            ns=[0]*(d+1)
            for k in range(d+1):
                ns[k]=st[k]-t[k]
                if k+1<=d: ns[k+1]+=t[k]
            nxt[tuple(ns)]+=mult*w
    cur=dict(nxt)
    print('step',step,cur)
for st,mult in cur.items():
    deg=[]
    for k in range(d+1): deg += [d-k]*st[k]
    print('state',st,'mult',mult,'deg',deg,'cnt',cnt_deg(tuple(deg)))
