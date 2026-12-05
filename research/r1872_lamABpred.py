# -*- coding: utf-8 -*-
import sys, json, math
sys.stdout.reconfigure(encoding='utf-8')
src=open('research/r1869_fit.py',encoding='utf-8').read()
# reuse float law: extract function ulaw_float by exec-ing up to the result section
head=src.split('res={}')[0]
g={}
exec(head,g)
ulaw=g['ulaw_float']; comb=math.comb
def lamAB_pred(d,k,law=None):
    if law is None: law=ulaw(d,k)
    m=k*(d-2)//d; dm=d*m
    assert k*(d-2)%d==0
    tot=0.0
    for u,P in enumerate(law):
        if P==0: continue
        tot+=P*(1.0 - comb(dm-u,d)/comb(dm,d) - (u*comb(dm-u,d-1)/comb(dm,d) if dm-u>=d-1 else 0.0))
    return m*k*tot
def binlaw(d,u):
    p=(d-2)/(d-1); return comb(d-1,u)*p**u*(1-p)**(d-1-u)
print('d=4: k, lambda_AB(exact u-law), using Bin only, measured MC (r1850)')
meas={8:1.9784,10:1.9864,12:1.9883,16:1.9923,20:1.9850,24:1.9613}
for k in [8,10,12,16,20,24,30,40,60,80]:
    law=ulaw(4,k); lb=[binlaw(4,u) for u in range(4)]
    print(' k=%3d  exactu=%8.5f  binonly=%8.5f  diff=%+.5f  MC=%s'%(k,lamAB_pred(4,k,law),lamAB_pred(4,k,lb),lamAB_pred(4,k,law)-lamAB_pred(4,k,lb),('%.4f'%meas[k]) if k in meas else '-'))
print('asymptote (d-2)^2/2 =',2.0)
print()
print('d=3:')
for k in [9,12,18,24,30,45,60]:
    law=ulaw(3,k); lb=[binlaw(3,u) for u in range(3)]
    print(' k=%3d  exactu=%8.5f  binonly=%8.5f  diff=%+.5f'%(k,lamAB_pred(3,k,law),lamAB_pred(3,k,lb),lamAB_pred(3,k,law)-lamAB_pred(3,k,lb)))
print('asymptote 0.5')
print()
print('d=5 (k multiple of 5):')
for k in [10,15,20,30,40,60]:
    law=ulaw(5,k); lb=[binlaw(5,u) for u in range(5)]
    print(' k=%3d  exactu=%8.5f  binonly=%8.5f  diff=%+.5f'%(k,lamAB_pred(5,k,law),lamAB_pred(5,k,lb),lamAB_pred(5,k,law)-lamAB_pred(5,k,lb)))
print('asymptote 4.5')
