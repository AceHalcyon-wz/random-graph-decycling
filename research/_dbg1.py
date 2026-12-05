# -*- coding: utf-8 -*-
import importlib.util, os, random
HERE=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location('rr',os.path.join(HERE,'r1531a_Rrec.py'))
rr=importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
TERMS=(0,1,2,3)
def padd(a,b): return rr.trim(rr.padd(a,b))
def psub(a,b): return rr.trim(rr.psub(a,b))
def shift(p): return [0]+list(p)
def divt(p):
    p=rr.trim(p)
    if len(p)==0: return [0]
    print('DIVT first coeff',p[0])
    return rr.trim(p[1:])
def report(n,E,e):
    e=tuple(sorted(e))
    N,X,R=rr.N_X_R(n,E,TERMS)
    n1,E1,_=rr.remove(n,E,e)
    n2,E2,t2=rr.contract(n,E,e,TERMS)
    N1,X1,R1=rr.N_X_R(n1,E1,TERMS)
    N2,X2,R2=rr.N_X_R(n2,E2,t2)
    MN=divt(psub(psub(N,shift(N1)),shift(shift(N2))))
    MR=divt(psub(psub(R,shift(R1)),shift(shift(R2))))
    pred=padd(MR, [2*c for c in rr.pmul(X1,X2)])
    print('e',e,'n2,terms2',n2,t2)
    print(' X',X,'X1',X1,'X2',X2)
    print(' MN',MN)
    print(' MR',MR)
    print(' MN-(MR+2X1X2)',psub(MN,pred))
    print(' nonneg MN',rr.nonneg(MN),'nonneg MR',rr.nonneg(MR),'R',R,'R1',R1,'R2',R2)
# R1534-A example: K4 on 0-3 plus 4 attached to 0,1,2
E=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3),(0,4),(1,4),(2,4)]
for e in [(0,4),(1,4),(2,4)]:
    report(5,E,e)
