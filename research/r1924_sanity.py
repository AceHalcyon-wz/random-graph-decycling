# -*- coding: utf-8 -*-
# r1924: sanity checks for d=5,6 at low density (ratio should be small constants)
exec(open('research/r1923_extra.py').read().split('jobs=')[0])
jobs=[(5,0.30,[1000,2000,4000]),(5,0.20,[2000,4000]),(6,0.30,[800,1600]),(6,0.20,[800,1600])]
for d,rho,ns in jobs:
    for n in ns:
        m=int(round(rho*n)); lr=lratio(d,n,m)
        print('d=%d rho=%.3f n=%5d m=%4d ratio=%.8g rate=%.6g'%(d,rho,n,m,math.exp(lr),lr/n),flush=True)
print('done')
