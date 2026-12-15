# -*- coding: utf-8 -*-
"""Python port of the reinforced Max-Sum decycler of Braunstein et al. (2016).
Algorithm and equations: arXiv:1603.08883, Sec. IV.C and Appendix C.1.
Original C++ implementation: https://github.com/abraunst/decycler (GPL-2.0).
This research port follows the published equations; it is not used as a proof.
"""
import json, sys, time
from pathlib import Path
import networkx as nx
import numpy as np
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from research.finiten.lp_load_field import sample_er
NEG=-1e20

def core_graph(G):
    C=nx.k_core(G,2)
    return C

def minsum(G,depth=20,maxit=300,beta=1e-3,mu=0.1,rho=1e-5,noise=1e-7,seed=0,maxdec=30,return_fields=False):
    rng=np.random.default_rng(seed)
    C=core_graph(G); nodes=list(C.nodes()); idx={v:i for i,v in enumerate(nodes)}; n=len(nodes)
    adj=[[] for _ in range(n)]
    for a,b in C.edges():
        i,j=idx[a],idx[b]; adj[i].append(j); adj[j].append(i)
    msg={}
    for i in range(n):
        for j in adj[i]: msg[(i,j)]=np.zeros((2,depth+1),float)
    H=np.zeros((n,depth+1),float); ext=rng.random((n,depth+1))*noise
    t=np.zeros(n,dtype=int); last=None; stable=0; err=0.0
    for ite in range(maxit):
        rein=beta*ite; perm=rng.permutation(n); err=0.0
        for i in perm:
            nb=adj[i]; d=len(nb)
            if d==0:
                H[i,:]=NEG; H[i,1]=0; continue
            Hi=rein*H[i]+ext[i]
            Hzz=np.empty((depth+1,d)); Hww=np.empty((depth+1,d))
            maxh=np.empty(d); maxh2=np.empty(d)
            for jj,j in enumerate(nb):
                h=msg[(j,i)]
                L0=np.empty(depth+1); L0[0]=h[0,0]
                for ti in range(1,depth+1): L0[ti]=max(L0[ti-1],h[0,ti])
                G1=np.empty(depth+1); G1[depth]=NEG
                for ti in range(depth-1,-1,-1): G1[ti]=max(G1[ti+1],h[1,ti+1])
                Hww[0,jj]=NEG; Hzz[0,jj]=NEG
                for ti in range(1,depth+1):
                    Hww[ti,jj]=L0[ti-1]
                    Hzz[ti,jj]=max(h[0,ti],G1[ti])
                maxh[jj]=max(h[0,0],G1[0]); maxh2[jj]=L0[depth]
            summaxh=float(maxh.sum()); summaxh2=float(maxh2.sum())
            SH=Hzz.sum(axis=1)
            diff=Hww-Hzz
            m1=np.full(depth+1,NEG); m2=np.full(depth+1,NEG); im1=np.zeros(depth+1,dtype=int)
            for ti in range(1,depth+1):
                order=np.argsort(diff[ti])[::-1]
                im1[ti]=order[0]; m1[ti]=diff[ti,order[0]]
                m2[ti]=diff[ti,order[1]] if d>1 else NEG
            for jj,j in enumerate(nb):
                U=np.empty((2,depth+1))
                U[0,0]=summaxh-maxh[jj]-mu; U[1,0]=NEG
                for ti in range(1,depth):
                    cav=SH[ti]-Hzz[ti,jj]
                    mx=max(0.0,m2[ti] if jj==im1[ti] else m1[ti])
                    U[0,ti]=cav-ti*rho; U[1,ti]=cav+mx-ti*rho
                U[0,depth]=summaxh2-maxh2[jj]-1; U[1,depth]=summaxh2-maxh2[jj]-1
                U+=Hi[None,:]
                U-=np.max(U)
                old=msg[(i,j)]; err=max(err,float(np.max(np.abs(U-old)))); msg[(i,j)]=U
            Ui=np.empty(depth+1)
            Ui[0]=summaxh-mu
            for ti in range(1,depth): Ui[ti]=SH[ti]+max(0.0,m1[ti])-ti*rho
            Ui[depth]=summaxh2-1
            H[i]+=Ui
            H[i]-=np.max(H[i])
        newt=np.argmax(H,axis=1)
        stable=stable+1 if last is not None and np.array_equal(newt,t) else 0
        t=newt; last=t.copy()
        if ite%10==0 or stable>=maxdec:
            pass
        if stable>=maxdec and err<1e-5: break
    seeds={nodes[i] for i in range(n) if t[i]==0}
    stats={"core_n":n,"core_m":C.number_of_edges(),"iterations":ite+1,"stable":stable,"err":err,"seeds":len(seeds)}
    return (seeds,stats,H,t) if return_fields else (seeds,stats)

def repair(G,seeds):
    H=G.copy(); H.remove_nodes_from(seeds); extra=[]
    while True:
        C=nx.k_core(H,2)
        if C.number_of_nodes()==0: break
        v=max(C.nodes(),key=lambda x:C.degree(x)); H.remove_node(v); extra.append(v)
    return H,extra

def probe(n,c=3.0,seed=1,maxit=300,depth=20,mu=0.1):
    u,v=sample_er(n,c,seed); G=nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(zip(u.tolist(),v.tolist()))
    t0=time.time(); seeds,stats=minsum(G,seed=seed,maxit=maxit,depth=depth,mu=mu); H,extra=repair(G,seeds)
    return {"n":n,"m":G.number_of_edges(),"seed":seed,"minsum_seeds":len(seeds),"repair_extra":len(extra),
            "deleted":n-H.number_of_nodes(),"density":(n-H.number_of_nodes())/n,"sec":time.time()-t0,**stats}

if __name__=="__main__":
    ns=[int(x) for x in sys.argv[1:]] or [500,1000]
    maxit=int(sys.argv[1]) if len(sys.argv)>1 else 300
    ns=[int(x) for x in sys.argv[2:]] or [500,1000]
    out=[probe(n,3.0,1000+n,maxit=maxit) for n in ns]
    p=ROOT/"decycling_results/finiten/r2500_minsum_probe.json"; p.write_text(json.dumps(out,indent=1),encoding="utf-8")
    print(json.dumps(out),flush=True)
