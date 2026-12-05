# -*- coding: utf-8 -*-
"""探测 R 与"交叉比值型行列式"的关系。"""
import importlib.util, os, itertools, sys
sys.stdout.reconfigure(encoding='utf-8')
HERE=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location('rr',os.path.join(HERE,'r1531a_Rrec.py'))
rr=importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
TERMS=(0,1,2,3)
PARTS=[(0,0,0,0),(0,0,0,1),(0,0,1,0),(0,0,1,1),(0,0,1,2),(0,1,0,0),(0,1,0,1),(0,1,0,2),(0,1,1,0),(0,1,1,1),(0,1,1,2),(0,1,2,0),(0,1,2,1),(0,1,2,2),(0,1,2,3)]
def same(p,i,j): return p[i]==p[j]
def getZ(n,E):
    d=rr.partition_polys(n,list(E),TERMS)
    return {p: rr.trim(d.get(p,[0])) for p in PARTS}
def pair_conn(Z,i,j,with_both='auto'):
    # Z_{i~j} = sum over partitions with i,j same
    r=[0]
    for p in PARTS:
        if same(p,i,j): r=rr.padd(r,Z[p])
    return r
def pmul(a,b): return rr.trim(rr.pmul(a,b))
def psub(a,b): return rr.trim(rr.psub(a,b))
def padd(a,b): return rr.trim(rr.padd(a,b))
def main():
    tests=[(4,[(0,1),(1,2),(2,3),(3,0)]),
           (5,[(0,1),(0,3),(1,2)]),
           (5,[(0,1),(0,4),(1,2),(2,3),(3,4),(0,2),(1,3)]),
           (6,[(0,1),(0,3),(1,4),(2,3),(2,4),(4,5),(0,2),(1,5)]),
           (6,[(0,4),(3,5),(2,5),(2,3),(2,4),(4,5),(1,4),(0,1),(0,3),(1,3)])]
    for n,E in tests:
        Z=getZ(n,E)
        R=rr.N_X_R(n,E,TERMS)[2]
        Zuv=pair_conn(Z,0,1); Zab=pair_conn(Z,2,3)
        Zua=pair_conn(Z,0,2); Zvb=pair_conn(Z,1,3)
        Zub=pair_conn(Z,0,3); Zva=pair_conn(Z,1,2)
        Ztot=[0]
        for p in PARTS: Ztot=padd(Ztot,Z[p])
        Z4=padd(Z[(0,0,0,0)],Z[(0,0,1,1)])
        det1=psub(pmul(Zuv,Zab),pmul(Ztot,Z4))       # covariance uv,ab
        det2=psub(pmul(Zua,Zvb),pmul(Zub,Zva))       # cross ratio
        print("n",n,"E",E)
        print("  R   ",R)
        print("  det1",det1)
        print("  det2",det2)
        print("  R-det1-det2?", psub(psub(R,det1),det2))
    print("--- Z 基本量演示 (n=5 第一个) ---")
    n,E=tests[1]; Z=getZ(n,E)
    for p in PARTS:
        if Z[p]!=[0]: print("  ",p,Z[p])
main()
