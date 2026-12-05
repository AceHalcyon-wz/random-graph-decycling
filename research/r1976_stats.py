# -*- coding: utf-8 -*-
import sys,json
sys.stdout.reconfigure(encoding='utf-8')
# d4 block series from r1969 (n=12..36) and r1974 (39,42,45,48)
A  =[(12,0.12814),(15,0.08536),(18,0.06565),(21,0.04559),(24,0.03337),(27,0.02528),(30,0.02229),(33,0.02028),(36,0.01538),(39,0.01414),(42,0.01133),(45,0.01088),(48,0.01036)]
Bm =[(12,-0.02934),(15,-0.00840),(18,0.02794),(21,0.03717),(24,0.03822),(27,0.02376),(30,0.01456),(33,0.02842),(36,0.02987),(39,0.03942),(42,0.10088),(45,0.01941),(48,0.01464)]
use=[b for n,b in Bm if 18<=n<=48 and n!=42]
m=len(use); mean=sum(use)/m; sd=(sum((x-mean)**2 for x in use)/(m-1))**0.5
print('B-1 plateau: m=%d mean=%.5f sem=%.5f sd=%.5f'%(m,mean,sd/m**0.5,sd))
# trend test: slope vs n on the same set
ns=[n for n,b in Bm if 18<=n<=48 and n!=42]; bs=use
nb=sum(ns)/m; sxx=sum((n-nb)**2 for n in ns); sxy=sum((n-nb)*(b-mean) for n,b in zip(ns,bs))
slope=sxy/sxx; s=(sum((b-mean-slope*(n-nb))**2 for n,b in zip(ns,bs))/(m-2))**0.5
print('slope=%.6f +- %.6f  (per n)'%(slope,s/(sxx**0.5)))
# sign flip interpolation between 15 and 18
x0,x1=-0.00840,0.02794
print('zero crossing n=%.2f'%(15+3*(0.0-x0)/(x1-x0)))
# check A*K vs 1+D/lambda
K=[8.44,13.58,18.88,28.94,45.53,67.47,94.25,124.25,195.00]
D=[0.073,0.172,0.293,0.423,0.756,1.184,2.065,3.179,4.667]
lam=[1.10,1.18,1.29,1.39,1.54,1.70,1.94,2.12,2.42]
nn=[12,15,18,21,24,27,30,33,36]
for i in range(9):
    a=A[i][1]; pred=(1+D[i]/lam[i])/K[i]
    print('%3d A=%.5f Apred=%.5f ratio=%.4f A*K=%.4f 1+D/lam=%.4f'%(nn[i],a,pred,a/pred,a*K[i],1+D[i]/lam[i]))
# C11 sequence
C11=[0.342,0.298,0.397,0.379,0.351,0.255,0.202,0.280,0.272,0.3345,0.7272,0.2032,0.1732]
print('C11:',C11)
print('DONE')