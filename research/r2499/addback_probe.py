# -*- coding: utf-8 -*-
"""One R2499 probe: greedy add-back after core fluid deletion."""
import json, sys
from pathlib import Path
import networkx as nx
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from research.finiten.lp_load_field import sample_er

class DSU:
    def __init__(self,n):
        self.p=list(range(n)); self.sz=[1]*n; self.cyc=[False]*n
    def find(self,x):
        while self.p[x]!=x:
            self.p[x]=self.p[self.p[x]]; x=self.p[x]
        return x
    def add_vertex(self,v,neighbors):
        # Return False if adding v would create a component with two cycles.
        roots=[]; ok=True
        for u in neighbors:
            r=self.find(u)
            if self.cyc[r]: ok=False; break
            roots.append(r)
        if not ok: return False
        # Merge all neighbor components, then attach v.
        self.p[v]=v; self.sz[v]=1; self.cyc[v]=False
        for r in set(roots):
            self.p[r]=v; self.sz[v]+=self.sz[r]; self.cyc[v]=self.cyc[v] or self.cyc[r]
        # If v has at least two edges into the same merged component, it creates one cycle.
        if len(neighbors)>=2 and len(set(roots))==1:
            self.cyc[v]=True
        return True

def deletion_set(G):
    H=G.copy(); deleted=[]
    while True:
        C=nx.k_core(H,2)
        if C.number_of_nodes()==0: break
        v=max(C.nodes(),key=lambda x:C.degree(x))
        deleted.append(v); H.remove_node(v)
    return H,deleted

def addback(G,kept,deleted,order):
    H=kept.copy(); ds=DSU(G.number_of_nodes())
    for v in kept:
        ds.p[v]=v; ds.sz[v]=1; ds.cyc[v]=False
    for a,b in H.edges():
        ra=ds.find(a); rb=ds.find(b)
        if ra==rb: ds.cyc[ra]=True
        else:
            ds.p[rb]=ra; ds.sz[ra]+=ds.sz[rb]; ds.cyc[ra]=ds.cyc[ra] or ds.cyc[rb]
    recovered=[]
    for v in order:
        if v in H: continue
        nb=list(G.neighbors(v))
        # Use a temporary copy of DSU state via rebuild for simplicity.
        trial=DSU(G.number_of_nodes())
        for x in H: trial.p[x]=x; trial.sz[x]=1; trial.cyc[x]=False
        for a,b in H.edges():
            ra=trial.find(a); rb=trial.find(b)
            if ra==rb: trial.cyc[ra]=True
            else:
                trial.p[rb]=ra; trial.sz[ra]+=trial.sz[rb]; trial.cyc[ra]=trial.cyc[ra] or trial.cyc[rb]
        if trial.add_vertex(v,nb):
            H.add_node(v); H.add_edges_from((v,u) for u in nb); ds=trial; recovered.append(v)
    return H,recovered

def probe(n,c=3.0,seed=1):
    u,v=sample_er(n,c,seed); G=nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(zip(u.tolist(),v.tolist()))
    kept,deleted=deletion_set(G)
    orders={
        "random":sorted(deleted,key=lambda x:seed*0+((x*1103515245+seed*12345)&0x7fffffff)),
        "lowdeg":sorted(deleted,key=lambda x:G.degree(x)),
        "highdeg":sorted(deleted,key=lambda x:-G.degree(x)),
    }
    rows=[]
    for name,order in orders.items():
        H,rec=addback(G,kept,deleted,order)
        rows.append({"order":name,"deleted":len(deleted),"recovered":len(rec),"final_deleted":n-H.number_of_nodes(),"deletion_density":(n-H.number_of_nodes())/n})
    return {"n":n,"m":G.number_of_edges(),"rows":rows}

if __name__=="__main__":
    ns=[int(x) for x in sys.argv[1:]] or [500,1000,2000]
    out=[probe(n,3.0,7000+n) for n in ns]
    p=ROOT/"decycling_results/finiten/r2499_addback_probe.json"; p.write_text(json.dumps(out,indent=1),encoding="utf-8")
    print(json.dumps(out),flush=True)
