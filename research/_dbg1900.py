import importlib.util,time,sys
from fractions import Fraction as Fr
import mpmath as mp
mp.mp.dps=50
spec=importlib.util.spec_from_file_location('m','research/r1900_ulaw_num.py')
# can't import (it runs main); instead exec only the defs: read file, cut at "out={}"
src=open('research/r1900_ulaw_num.py','r',encoding='utf-8').read()
cut=src.index('out={}')
g={'__name__':'m'}
exec(src[:cut],g)
DEG=1; g['DEG']=1
globals().update({k:v for k,v in g.items() if k not in ('__name__',)})
from math import comb
def sp_comb(a,b): return mp.mpf(comb(a,b)) if 0<=b<=a else mp.mpf(0)
d=3; NW=8
exec("",globals())
# replicate build pieces
def cn(n):
    return -(mp.mpf(sp_comb(d-2+n,n))/mp.mpf(d-1)**n - mp.mpf(sp_comb(d-2+n-1,n-1))/mp.mpf(d-1)**(n-1))
gser={Fr(n):pconst(cn(n+2)) for n in range(0,NW+2)}
phi=spowp(gser,Fr(1,2),NW+4); print('phi keys',len(phi),max(phi.keys()),flush=True)
L=sinvp(phi,NW+4); print('L keys',len(L),min(L.keys()),max(L.keys()),flush=True)
t0=time.time()
for n in range(1,NW+1):
    pn={Fr(0):pconst(1)}
    for _ in range(n): pn=smul(pn,L)
    print(' n',n,'terms',len(pn),'%.2fs'%(time.time()-t0),flush=True)
