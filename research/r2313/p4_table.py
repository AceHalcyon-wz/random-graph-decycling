import sys
from collections import defaultdict
sys.path.insert(0,'research/r2313')
from census_phi import finfo
H=[(0,1),(0,3),(2,3)]; nv=4
m=len(H); F=[]; info={}
for mask in range(1<<m):
    f=finfo(mask,H,nv)
    if f is not None: F.append(mask); info[mask]=f
print('H edges',H,'terminals 0,1,2')
cells=defaultdict(int)
for R in F:
    for B in F:
        cells[(info[R][0],info[B][0])]+=1
print('cells:',dict(cells))
# per degree m_tot
tab=defaultdict(lambda: defaultdict(int))
for R in F:
    for B in F:
        tab[R.bit_count()+B.bit_count()][(info[R][0],info[B][0])]+=1
A={'n','b','c'}; Bs={'n','a','c'}
for mt in sorted(tab):
    pos=sum(v for (x,y),v in tab[mt].items() if x in A and y in Bs)
    neg=sum(v for (x,y),v in tab[mt].items() if x=='n')
    print('degree',mt,'pos',pos,'neg',neg,'diff',pos-neg)
# P4 T_c via sympy
import sympy as sp
t=sp.symbols('t')
# verify T_c=0: compute Z, Zu~v, Zv~w, Z1, Z5 by brute
def cls(mask):
    return info[mask][0]
Z=sum(t**F_.bit_count() for F_ in F)
Zuv=sum(t**F_.bit_count() for F_ in F if info[F_][0] in ('n','b','c'))
Zvw=sum(t**F_.bit_count() for F_ in F if info[F_][0] in ('n','a','c'))
Z1=sum(t**F_.bit_count() for F_ in F if info[F_][0]=='n')
print('T =',sp.expand(Zuv*Zvw-Z1*Z))
