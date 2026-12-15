# -*- coding: utf-8 -*-
"""Spanning-tree cotree vertex-cover constructions for pseudoforests."""
import json
import sys
import time
from collections import deque
from pathlib import Path

import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from research.r2472.lp_floor_extend import sample_er


def spanning_tree(n,edges,kind,rng):
    adj=[[] for _ in range(n)]
    for eid,(a,b) in enumerate(edges):
        a=int(a); b=int(b); adj[a].append((b,eid)); adj[b].append((a,eid))
    parent=[-2]*n; pedge=[-1]*n
    import heapq
    for root in range(n):
        if parent[root]!=-2: continue
        parent[root]=-1
        if kind=="dfs":
            stack=[root]
            while stack:
                v=stack.pop()
                nei=adj[v][:]; rng.shuffle(nei)
                for u,eid in nei:
                    if parent[u]==-2:
                        parent[u]=v; pedge[u]=eid; stack.append(u)
        elif kind=="bfs":
            q=deque([root])
            while q:
                v=q.popleft()
                nei=adj[v][:]; rng.shuffle(nei)
                for u,eid in nei:
                    if parent[u]==-2:
                        parent[u]=v; pedge[u]=eid; q.append(u)
        else:
            seen={root}; heap=[]
            for u,eid in adj[root]: heap.append((rng.random(),u,root,eid))
            heapq.heapify(heap)
            while heap:
                _,u,v,eid=heapq.heappop(heap)
                if u in seen: continue
                seen.add(u); parent[u]=v; pedge[u]=eid
                for w,e2 in adj[u]:
                    if w not in seen: heapq.heappush(heap,(rng.random(),w,u,e2))
    assert all(p!=-2 for p in parent)
    return set(pedge)


def greedy_cover(n,edges,mode):
    import heapq
    adj=[set() for _ in range(n)]
    for a,b in edges: adj[a].add(b); adj[b].add(a)
    static=[len(a) for a in adj]
    alive=[True]*n; cover=set()
    if mode=="static":
        for v in sorted(range(n),key=lambda z:(-static[z],z)):
            if adj[v]:
                cover.add(v); alive[v]=False
                for w in list(adj[v]): adj[w].discard(v)
                adj[v].clear()
        return cover
    heap=[(-len(adj[v]),v) for v in range(n) if adj[v]]
    heapq.heapify(heap)
    while heap:
        negd,v=heapq.heappop(heap)
        if not alive[v] or -negd!=len(adj[v]): continue
        cover.add(v); alive[v]=False
        for w in list(adj[v]):
            adj[w].discard(v)
            if alive[w]: heapq.heappush(heap,(-len(adj[w]),w))
        adj[v].clear()
    return cover


def verify_forest(n,edges,cover):
    parent=list(range(n))
    def find(a):
        while parent[a]!=a:
            parent[a]=parent[parent[a]]; a=parent[a]
        return a
    for a,b in edges:
        a=int(a); b=int(b)
        if a in cover or b in cover: continue
        ra,rb=find(a),find(b)
        if ra==rb: return False
        parent[rb]=ra
    return True


def main():
    rng=np.random.default_rng(24741)
    n=20000; edges=sample_er(n,3.0,rng)
    out=[]
    for kind in ("dfs","bfs","prim"):
        tree=spanning_tree(n,edges,kind,rng)
        cotree=[e for i,e in enumerate(edges) if i not in tree]
        for mode in ("deg","static"):
            t0=time.time(); cover=greedy_cover(n,cotree,mode)
            row={"kind":kind,"mode":mode,"tree_edges":len(tree),"cotree_edges":len(cotree),
                 "cover":len(cover),"frac":len(cover)/n,"forest_ok":verify_forest(n,edges,cover),
                 "sec":time.time()-t0}
            out.append(row); print(json.dumps(row),flush=True)
    p=ROOT/"decycling_results/finiten/r2474_spanning_tree_cover.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")


if __name__=="__main__":
    main()
