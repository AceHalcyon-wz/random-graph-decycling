# -*- coding: utf-8 -*-
"""Exact tree DP for pseudoforest deletion on cactus graphs."""
import json
import sys
from pathlib import Path

import networkx as nx
import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from research.r2471.test_avgdeg_bound import e0_fast

INF=10**9


def cactus_dp(G):
    blocks=list(nx.biconnected_components(G))
    for comp in nx.connected_components(G):
        if len(comp)==1 and not any(set(comp)<=b for b in blocks):
            blocks.append(set(comp))
    T=nx.Graph()
    for i,B in enumerate(blocks):
        T.add_node(("B",i))
        for v in B:
            T.add_node(("V",v)); T.add_edge(("B",i),("V",v))
    assert nx.is_tree(T)
    block_of={("B",i):G.subgraph(B) for i,B in enumerate(blocks)}
    cut={v for v in G if G.degree(v)>=2 and sum(v in B for B in blocks)>=2}
    if not any(G.subgraph(B).number_of_edges()==G.subgraph(B).number_of_nodes() for B in blocks):
        return 0
    if not cut:
        return 0
    root=("V",next(iter(cut)))

    def rec(node,parent):
        children=[(ch,rec(ch,node)) for ch in T[node] if ch!=parent]
        if node[0]=="V":
            keep=[0,INF]
            for _,state in children:
                nb=[INF,INF]
                for a in range(2):
                    for b in range(2):
                        if a+b<=1:
                            nb[a+b]=min(nb[a+b],keep[a]+state[b])
                keep=nb
            dele=1+sum(state[2] for _,state in children) if node[1] in cut else INF
            return (keep[0],keep[1],dele)

        B=block_of[node]
        p=parent[1]
        if B.number_of_edges()==B.number_of_nodes()-1:
            v=next(v for v in B if v!=p)
            st=children[0][1]
            return (min(st[0],st[2]),st[1],min(st[0],st[1],st[2]))

        # Cycle block: linearize at the parent vertex.
        first=next(iter(B.neighbors(p)))
        order=[p,first]
        prev,cur=p,first
        while cur!=p:
            nxt=next(w for w in B.neighbors(cur) if w!=prev)
            prev,cur=cur,nxt
            if cur!=p: order.append(cur)
        child_order=order[1:]
        states={ch[1]:st for ch,st in children}

        def delete_cost(v):
            return states[v][2] if v in cut else 1

        # Parent kept: enumerate the first deleted vertex on the cycle.
        ans=[INF,INF]
        ans[1]=sum(states[v][0] for v in child_order)  # intact cycle
        for i,d in enumerate(child_order):
            scan=child_order[i+1:]+[p]+child_order[:i]
            # State: seen parent, parent segment closed, parent cycles,
            # current segment cycles.
            dp={(False,False,0,0):delete_cost(d)}
            for v in scan:
                nd={}
                if v==p:
                    for (seen,closed,pc,cc),cost in dp.items():
                        key=(True,closed,pc,cc)
                        nd[key]=min(nd.get(key,INF),cost)
                else:
                    st=states[v]
                    for (seen,closed,pc,cc),cost in dp.items():
                        for kc in (0,1):
                            if cc+kc<=1:
                                key=(seen,closed,pc,cc+kc)
                                nd[key]=min(nd.get(key,INF),cost+st[kc])
                        if seen and not closed:
                            key=(True,True,cc,0)
                        else:
                            key=(seen,closed,pc,0)
                        nd[key]=min(nd.get(key,INF),cost+delete_cost(v))
                dp=nd
            for (seen,closed,pc,cc),cost in dp.items():
                if seen:
                    state=pc if closed else cc
                    ans[state]=min(ans[state],cost)

        # Parent deleted: every segment is independent.
        dp2={0:0}
        for v in child_order:
            st=states[v]; nd={}
            for cc,cost in dp2.items():
                for kc in (0,1):
                    if cc+kc<=1:
                        nd[cc+kc]=min(nd.get(cc+kc,INF),cost+st[kc])
                nd[0]=min(nd.get(0,INF),cost+delete_cost(v))
            dp2=nd
        pdel=min(dp2.values())
        return (ans[0],ans[1],pdel)

    st=rec(root,None)
    return min(st)


def random_cactus(n,rng):
    G=nx.Graph(); G.add_nodes_from(range(n))
    if n<3: return G
    k=int(rng.integers(3,n+1)); G.add_edges_from((i,(i+1)%k) for i in range(k))
    nextv=k
    while nextv<n:
        v=int(rng.integers(0,nextv))
        if rng.random()<0.35:
            G.add_edge(v,nextv); nextv+=1
        else:
            maxlen=min(5,n-nextv+1)
            if maxlen<3:
                G.add_edge(v,nextv); nextv+=1; continue
            ell=int(rng.integers(3,maxlen+1))
            cyc=[v]+list(range(nextv,nextv+ell-1))
            G.add_edges_from((cyc[i],cyc[(i+1)%ell]) for i in range(ell))
            nextv+=ell-1
    return G


def main():
    rng=np.random.default_rng(24750)
    checked=0; bad=[]
    for n in range(3,13):
        for rep in range(300):
            G=random_cactus(n,rng)
            if not nx.is_connected(G): continue
            edges=list(G.edges())
            exact=e0_fast(n,edges)
            dp=cactus_dp(G)
            checked+=1
            if exact!=dp:
                bad.append({"n":n,"edges":edges,"exact":exact,"dp":dp})
                break
        if bad: break
    # Path and star controls.
    controls=[]
    for b in (2,3,4,5):
        P=nx.Graph(); P.add_edges_from([(0,1),(1,2),(2,0)]); attach=2; v=3
        for i in range(1,b):
            P.add_edge(attach,v); P.add_edges_from([(v,v+1),(v+1,v+2),(v+2,v)])
            attach=v+2; v+=3
        controls.append({"name":f"path{b}","n":P.number_of_nodes(),"exact":e0_fast(P.number_of_nodes(),list(P.edges())),"dp":cactus_dp(P)})
    S=nx.Graph(); S.add_edges_from([(0,1),(1,2),(2,0)])
    v=3
    for i in range(4):
        S.add_edges_from([(0,v),(v,v+1),(v+1,0)]); v+=2
    controls.append({"name":"star5","n":S.number_of_nodes(),"exact":e0_fast(S.number_of_nodes(),list(S.edges())),"dp":cactus_dp(S)})
    out={"checked":checked,"bad":bad,"controls":controls}
    p=ROOT/"decycling_results/finiten/r2475_cactus_dp_gate.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")
    print(json.dumps(out),flush=True)
    assert not bad


if __name__=="__main__":
    main()
