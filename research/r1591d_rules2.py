# -*- coding: utf-8 -*-
# r1591d_rules2.py : GAP-61 canonical selection rules (existential form).
#  S1: among TN non-edges, one at max BFS distance from the terminal
#  S2: among TN non-edges, one with max non-terminal degree
#  S3: among TN non-edges, one with min non-terminal degree
#  S5: TT non-edges (add terminal-terminal edge) -- good?
#  S6: any non-edge incident to a min-degree vertex (any type)
#  lex: lexicographically first non-edge (control; expect failures)
# Domains: random simple+multi n=4..9 D=4..8, dense graphs, theta/triangle chains.
# Deterministic xorshift; JSON on stdout.
import json
from collections import deque

class Rng:
    def __init__(self, seed): self.s = (seed & 0xFFFFFFFF) or 1
    def next(self):
        x = self.s
        x ^= (x << 13) & 0xFFFFFFFF; x ^= x >> 17; x ^= (x << 5) & 0xFFFFFFFF
        self.s = x; return x
    def below(self, k): return self.next() % k
    def choice(self, seq): return seq[self.below(len(seq))]

SGN6 = {('S','I'):1,('P','T1'):-1,('P','T2'):-1,('T1','T2'):-1,('P','S'):-1,('P','P'):-1}

def labels_of(n, edges, mask):
    par = list(range(n))
    def find(a):
        while par[a] != a:
            par[a] = par[par[a]]; a = par[a]
        return a
    for i,(u,v) in enumerate(edges):
        if (mask>>i)&1:
            ru,rv = find(u),find(v)
            if ru==rv: return None
            par[ru]=rv
    mp={}; out=[0]*n
    for x in range(n):
        r=find(x)
        if r not in mp: mp[r]=len(mp)
        out[x]=mp[r]
    return out

def t3(la):
    a,b,c = la[0],la[1],la[2]
    if a==b==c: return 'I'
    if a==b: return 'T1'
    if a==c: return 'T2'
    if b==c: return 'P'
    return 'S'

def S6(n, edges):
    m=len(edges); full=(1<<m)-1; s=0
    for mask in range(1<<m):
        la=labels_of(n,edges,mask)
        if la is None: continue
        lb=labels_of(n,edges,full^mask)
        if lb is None: continue
        s+=SGN6.get((t3(la),t3(lb)),0)
    return s

def bfs_dist(n, adj, src):
    dist=[-1]*n; dist[src]=0; q=deque([src])
    while q:
        u=q.popleft()
        for v in adj[u]:
            if dist[v]<0: dist[v]=dist[u]+1; q.append(v)
    return dist

def run(n, E, stats, viol_log):
    S=S6(n,E)
    eset=set(E)
    ne=[(i,j) for i in range(n) for j in range(i+1,n) if (i,j) not in eset]
    if not ne: return False
    good=set(e for e in ne if S6(n,E+[e])>=S)
    if not good:
        viol_log['NOGOOD'].append((n,E,S)); return True
    adj=[set() for _ in range(n)]
    deg=[0]*n
    for (x,y) in E: adj[x].add(y); adj[y].add(x); deg[x]+=1; deg[y]+=1
    TN=[e for e in ne if (e[0]<3)!=(e[1]<3)]
    TT=[e for e in ne if e[0]<3 and e[1]<3]
    mind=min(deg)
    S6sel=[e for e in ne if deg[e[0]]==mind or deg[e[1]]==mind]
    if TN:
        dists={}
        for e in TN:
            t=e[0] if e[0]<3 else e[1]; x=e[1] if e[0]<3 else e[0]
            d=bfs_dist(n,adj,t)
            dists[e]=d[x] if d[x]>=0 else 10**6
        mx=max(dists.values()); mn=min(dists.values())
        sel={'S1':[e for e in TN if dists[e]==mx],
             'S3d':[e for e in TN if dists[e]==mn]}
        xdeg={e:(deg[e[1]] if e[0]<3 else deg[e[0]]) for e in TN}
        sel['S2']=[e for e in TN if xdeg[e]==max(xdeg.values())]
        sel['S3']=[e for e in TN if xdeg[e]==min(xdeg.values())]
        for k,s in sel.items():
            stats[k]['g']+=1
            if not (good & set(s)): stats[k]['f']+=1
    if TT:
        stats['S5']['g']+=1
        if not (good & set(TT)): stats['S5']['f']+=1
    if S6sel:
        stats['S6']['g']+=1
        if not (good & set(S6sel)): stats['S6']['f']+=1
    stats['lex']['g']+=1
    if ne[0] not in good: stats['lex']['f']+=1
    return True

def main():
    rng=Rng(20261026)
    stats={k:dict(g=0,f=0) for k in ('S1','S2','S3','S3d','S5','S6','lex')}
    viol={'NOGOOD':[]}
    graphs=0
    for n in (4,5,6,7,8,9):
        for D in (4,5,6,7,8):
            m=2*n-D
            if m<0 or m>n*(n-1)//2: continue
            for rep in range(16):
                pool=[(i,j) for i in range(n) for j in range(i+1,n)]
                E=[rng.choice(pool) for _ in range(m)]
                if any(a==b for (a,b) in E): continue
                graphs+=run(n,E,stats,viol)+0
    # dense: keep only 1-4 non-edges
    for n in (5,6):
        for rep in range(10):
            pool=[(i,j) for i in range(n) for j in range(i+1,n)]
            kdrop=rng.below(4)+1
            E=[e for e in pool if rng.below(len(pool))>=kdrop]
            E=sorted(set(E))
            graphs+=run(n,E,stats,viol)+0
    # structured: triangle chains and theta
    fams=[]
    fams.append((7,[(0,3),(3,4),(4,1),(1,5),(5,2),(2,6),(6,3)]))
    fams.append((8,[(0,3),(3,4),(4,1),(1,5),(5,2),(2,6),(6,7),(7,4)]))
    fams.append((6,[(0,3),(0,4),(1,3),(1,4),(2,3),(2,4)]))
    fams.append((9,[(0,3),(3,4),(4,0),(1,4),(4,5),(5,1),(2,5),(5,6),(6,2)]))
    for n,E in fams: graphs+=run(n,E,stats,viol)+0
    out=dict(graphs=graphs,stats=stats,nogood=viol['NOGOOD'][:8])
    print('graphs',graphs)
    for k in stats: print(k,stats[k])
    print('NOGOOD count',len(viol['NOGOOD']))
    print('JSON_BEGIN')
    print(json.dumps(out,ensure_ascii=False))
    print('JSON_END')

if __name__=='__main__':
    main()
