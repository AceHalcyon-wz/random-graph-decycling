# -*- coding: utf-8 -*-
import io, os, sys, json, itertools, random, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1531a_Rrec import N_X_R, contract, remove, padd, psub, trim, nonneg
TERMS=(0,1,2,3)
CACHE={}
def Rof(n,E):
    key=(n,tuple(sorted(tuple(sorted(e)) for e in E)))
    if key in CACHE: return CACHE[key]
    v=N_X_R(n,list(key[1]),TERMS)[2]
    CACHE[key]=v
    return v
def edge_M(n,E,e):
    if sum(1 for v in e if v in TERMS)==2: return (False,None,None)
    ne,nr,_=remove(n,E,e)
    nc,Ec,tc=contract(n,E,e,TERMS)
    if len(set(tc))!=4: return (False,None,None)
    R=Rof(n,E); R1=Rof(ne,nr); R2=Rof(nc,Ec)
    num=trim(psub(psub(R,R1),[0,0]+list(R2)))
    if not num: return (True,[0],True)
    if num[0]!=0: return (True,num,False)
    M=trim(num[1:])
    return (True,M,nonneg(M))
def scan(n,E):
    E=[tuple(sorted(e)) for e in E]
    good=[];bad=[];infeas=0
    for e in E:
        f,M,g=edge_M(n,E,e)
        if not f: infeas+=1; continue
        (good if g else bad).append((e,M))
    return good,bad,infeas

def run(name, graphs, maxex=6):
    t0=time.time(); nusable=0; nogood=[]; Rneg=[]; nG=0
    for (n,E) in graphs:
        nG+=1
        R=Rof(n,E)
        if not nonneg(R): Rneg.append((n,E,R))
        g,b,inf=scan(n,E)
        if g or b: nusable+=1
        if (g or b) and not g: nogood.append((n,sorted(E),[e for e,_ in b]))
    print(name,"graphs",nG,"usable",nusable,"NOGOOD",len(nogood),"Rneg",len(Rneg),"%.1fs"%(time.time()-t0))
    for x in nogood[:maxex]: print("  NOGOOD",x[0],x[1])
    for x in Rneg[:maxex]: print("  RNEG",x[0],x[1],x[2])
    return {"graphs":nG,"usable":nusable,"nogood":[(n,[list(e) for e in E],[[list(e) for e in b]]) for n,E,b in nogood],
            "Rneg":[(n,[list(e) for e in E],R) for n,E,R in Rneg]}

def main():
    out={}
    # exhaustive n=5
    V5=list(itertools.combinations(range(5),2)); gl=[]
    for mask in range(1<<len(V5)):
        E=[V5[i] for i in range(len(V5)) if mask>>i&1]
        if not E: continue
        gl.append((5,E))
    out["n5_exhaustive"]=run("n5_exhaustive",gl)
    # random n=6
    for n,cnt,p in ((6,150,0.45),(7,90,0.35)):
        Vn=list(itertools.combinations(range(n),2)); gl=[]
        random.seed(11+n)
        for _ in range(cnt):
            E=[e for e in Vn if random.random()<p]
            if len(E)==0: continue
            gl.append((n,E))
        out["rand_n%d"%n]=run("rand_n%d"%n,gl)
    io.open("decycling_results/finiten/r1542c_census.json","w",encoding="utf-8").write(json.dumps(out,ensure_ascii=False,indent=1))
main()
