import sys, math, itertools
sys.path.insert(0,'research'); sys.stdout.reconfigure(encoding='utf-8')
from r1671_exactR import cnt_deg
from itertools import product, combinations
from collections import defaultdict
from math import comb

def cross_dp(d,n,m,fix):
    start=tuple([n-m]+[0]*d); cur={start:1}
    for step in range(m):
        nxt=defaultdict(int)
        top=d if fix else d+1
        for st,mult in cur.items():
            for t in product(*[range(0,min(st[k],d)+1) for k in range(top)]):
                if sum(t)!=d: continue
                w=1
                for k in range(top):
                    w*=comb(st[k],t[k])
                    if w==0: break
                if w==0: continue
                tt=list(t)+[0]*(d+1-top)
                ns=[st[k]-tt[k] for k in range(d+1)]
                for k in range(d):
                    ns[k+1]+=tt[k]
                nxt[tuple(ns)]+=mult*w
        cur=dict(nxt)
    tot=0
    for st,mult in cur.items():
        deg=[]
        for k in range(d+1): deg += [d-k]*st[k]
        tot += mult*cnt_deg(tuple(deg))
    return tot

def cyc_graphs(n):
    def cycles_of(p):
        seen=[False]*n; cyc=[]
        for i in range(n):
            if not seen[i]:
                c=[]; j=i
                while not seen[j]:
                    seen[j]=True; c.append(j); j=p[j]
                cyc.append(c)
        return cyc
    G=set()
    for p in itertools.permutations(range(n)):
        cyc=cycles_of(p)
        if any(len(c)<3 for c in cyc): continue
        G.add(frozenset(frozenset((c[i],c[(i+1)%len(c)])) for c in cyc for i in range(len(c))))
    return G

for (n,m) in [(8,4),(10,5)]:
    G=cyc_graphs(n)
    Nc=sum(1 for E in G if not any(frozenset((i,j)) in E for i in range(m) for j in range(i+1,m)))
    Etot=0
    for E in G:
        c=0
        for T in combinations(range(n),m):
            if not any(frozenset((T[i],T[j])) in E for i in range(len(T)) for j in range(i+1,len(T))): c+=1
        Etot+=c
    d=2
    cf=cross_dp(d,n,m,True); cb=cross_dp(d,n,m,False)
    print('n=%d m=%d |G|=%d  brute Ncross=%d  DP_fixed=%d  DP_buggy=%d'%(n,m,len(G),Nc,cf,cb),flush=True)
    print('   brute E[X_m]=%.8f  C(n,m)Nc/|G|=%.8f  fixed=%.8f  buggy=%.8f'%(
        Etot/len(G), comb(n,m)*Nc/len(G), comb(n,m)*cf/len(G), comb(n,m)*cb/len(G)),flush=True)
