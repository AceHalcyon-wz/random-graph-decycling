# -*- coding: utf-8 -*-
import sys, math
sys.stdout.reconfigure(encoding='utf-8')
exec(open('research/r1839_final.py').read().split("PI=json.load")[0])
for d in (5,6,7):
    K=40; F,la,ld=series_marked(d,K)
    print('d=%d'%d)
    for n in (16,20,24,18,21,28):
        k=(d*n)//(2*d-2)
        if (2*d-2)*k!=d*n: continue
        ck=math.factorial(k)*F[k]
        U=2.0**(d*k)*ck/(math.comb(d*k,2*k)*math.prod(range(2*k-1,0,-2)))
        print('   n=%2d k=%2d U_n=%.5f lamA_pf_pred=%.4f lamAB_pred=%.3f'%(n,k,U,la[k]+ld[k],((d-2)**2)/2.0))
