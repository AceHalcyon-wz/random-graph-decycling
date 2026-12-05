# -*- coding: utf-8 -*-
import json,math,random
def bm(xs,B=800,seed=7):
    rnd=random.Random(seed); G=len(xs); ms=[]
    for _ in range(B):
        s=0.0
        for _ in range(G): s+=xs[rnd.randrange(G)]
        ms.append(s/G)
    ms.sort(); return sum(ms)/B,(ms[int(0.84*B)]-ms[int(0.16*B)])/2
for r in json.load(open('logs/r1960_beta_test.json')):
    er,es=bm(r['raws']); ep,eps=bm(r['pfs'])
    b=math.log(er/ep)/r['n']; bs=math.sqrt((es/er)**2+(eps/ep)**2)/r['n']
    print('n=%2d d=%d G=%3d beta=%.4f +- %.4f'%(r['n'],r['d'],r['G'],b,bs))
