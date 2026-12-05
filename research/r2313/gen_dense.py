# -*- coding: utf-8 -*-
"""Dense adversarial generalized test: n=7, m up to 15, all edges, random marks."""
import random, sympy as sp, time
from general_dc import classes_marks, delete, contract, vec
t=sp.symbols('t')
def signP(P):
    P=sp.expand(P)
    if P==0: return 0
    return 1 if all(c>=0 for c in sp.Poly(P,t).all_coeffs()) else -1
def check(H,nv,marks):
    bad=[]
    for h in range(len(H)):
        H0=delete(H,h); H1,n1,idx=contract(H,nv,h)
        marks1=tuple(idx[m] if m!=H[h][1] else idx[H[h][0]] for m in marks)
        X0,Y0,N0,Z0=vec(classes_marks(H0,nv,marks)); X1,Y1,N1,Z1=vec(classes_marks(H1,n1,marks1))
        C=sp.expand(X0*Y1+X1*Y0-N0*Z1-N1*Z0)
        if signP(C)<0: bad.append((h,sp.factor(C)))
    return bad
random.seed(777)
st=time.time(); tot=0; fails=0; ex=[]
family=[]
# structured dense: K4..K6 already; add K6 minus edge, K_{3,3}+diagonals, wheel, etc.
K6=[(i,j) for i in range(6) for j in range(i+1,6)]
family.append(('K6-e01',[e for e in K6 if e!=(0,1)],6))
family.append(('K6-e34',[e for e in K6 if e!=(3,4)],6))
K7=[(i,j) for i in range(7) for j in range(i+1,7)][:15]
family.append(('K7prefix15',K7,7))
family.append(('K_{3,4}+matching',[(i,3+j) for i in range(3) for j in range(4)]+[(3,4),(5,6)],7))
for name,H,nv in family:
    marks=(0,1,2)
    bad=check(H,nv,marks); tot+=len(H)
    if bad: fails+=1; ex.append((name,H,marks,bad[:2]))
    print(name,'edges',len(H),'bad',len(bad),'%.0fs'%(time.time()-st))
for trial in range(14):
    n=7; allp=[(i,j) for i in range(n) for j in range(i+1,n)]
    m=random.randint(13,15)
    H=random.sample(allp,m)
    marks=tuple(random.randrange(n) for _ in range(3))
    bad=check(H,n,marks); tot+=len(H)
    if bad:
        fails+=1; ex.append(('rand%d'%trial,H,marks,bad[:2]))
    print('rand',trial,'m',m,'marks',marks,'bad',len(bad),'%.0fs'%(time.time()-st))
print('DONE edges',tot,'neg cases',fails)
for name,H,marks,bad in ex:
    print('FAIL',name,'marks',marks,'H',H)
    for h,f in bad: print('  h',h,str(f)[:160])
