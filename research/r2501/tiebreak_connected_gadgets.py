# -*- coding: utf-8 -*-
import json, sys
from functools import lru_cache
from pathlib import Path
import networkx as nx
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
GADGET=[(0,1),(0,2),(0,4),(0,5),(1,4),(1,5),(2,3),(2,4),(2,5),(3,4),(3,5)]

def build(k):
    G=nx.Graph()
    for i in range(k):
        off=6*i; G.add_nodes_from(range(off,off+6)); G.add_edges_from((off+a,off+b) for a,b in GADGET)
    # Two paths between consecutive gadgets, forming a connected 2-core.
    nxt=6*k
    for i in range(k):
        j=(i+1)%k; off=6*i; off2=6*j
        for _ in range(2):
            a=nxt; b=nxt+1; nxt+=2
            G.add_edge(off+1,a); G.add_edge(a,b); G.add_edge(b,off2+3)
    return G

def extrema(G):
    nodes=list(G.nodes()); idx={v:i for i,v in enumerate(nodes)}; n=len(nodes); adj=[0]*n
    for a,b in G.edges(): i,j=idx[a],idx[b]; adj[i]|=1<<j; adj[j]|=1<<i
    full=(1<<n)-1
    @lru_cache(None)
    def core(mask):
        deg=[(adj[i]&mask).bit_count() for i in range(n)]
        q=[i for i in range(n) if (mask>>i)&1 and deg[i]<2]
        while q:
            i=q.pop()
            if not ((mask>>i)&1): continue
            mask^=1<<i; nb=adj[i]&mask
            while nb:
                l=nb&-nb; j=l.bit_length()-1; nb^=l; deg[j]-=1
                if deg[j]<2: q.append(j)
        return mask
    @lru_cache(None)
    def solve(mask):
        c=core(mask)
        if c==0: return (0,0)
        md=max((adj[i]&c).bit_count() for i in range(n) if (c>>i)&1)
        cand=[i for i in range(n) if (c>>i)&1 and (adj[i]&c).bit_count()==md]
        vals=[solve(c^(1<<i)) for i in cand]
        return (1+min(v[0] for v in vals),1+max(v[1] for v in vals))
    return solve(full),len(solve.cache_info().__str__())

def main():
    rows=[]
    for k in (1,2,3):
        G=build(k); (lo,hi),_=extrema(G); delta=max(dict(G.degree()).values())
        rows.append({"k":k,"n":G.number_of_nodes(),"delta":delta,"min":lo,"max":hi,"spread":hi-lo,"core_components":nx.number_connected_components(nx.k_core(G,2))})
    p=ROOT/"decycling_results/finiten/r2501_tiebreak_connected_gadgets.json"; p.write_text(json.dumps(rows,indent=1),encoding="utf-8")
    print(json.dumps(rows),flush=True)
if __name__=="__main__": main()
