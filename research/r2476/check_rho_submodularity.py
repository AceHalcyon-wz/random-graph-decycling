# -*- coding: utf-8 -*-
import sys
from pathlib import Path

import networkx as nx
import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from research.r2472.lp_floor_extend import sample_er


def rho(n,edges,mask):
    G=nx.Graph(); G.add_nodes_from(i for i in range(n) if mask>>i&1); G.add_edges_from((int(a),int(b)) for a,b in edges if mask>>int(a)&1 and mask>>int(b)&1)
    return sum(max(0,(G.subgraph(c).number_of_edges()-G.subgraph(c).number_of_nodes()+1)//2) for c in nx.connected_components(G))


def main():
    rng=np.random.default_rng(24763)
    for n in (5,6,7):
        edges=sample_er(n,3.0,rng)
        vals=[rho(n,edges,m) for m in range(1<<n)]
        bad=None; signs=set()
        for a in range(1<<n):
            for b in range(1<<n):
                d=vals[a]+vals[b]-vals[a|b]-vals[a&b]
                if d>1e-9:
                    bad=(a,b,d,vals[a],vals[b],vals[a|b],vals[a&b]); break
                if d: signs.add(-1)
            if bad: break
        print(n,len(edges),'bad',bad,'signs',signs)


if __name__=="__main__": main()
