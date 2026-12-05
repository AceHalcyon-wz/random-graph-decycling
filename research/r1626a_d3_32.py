
import json,sys,glob,math
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
rows=[]
for fn in sorted(glob.glob('logs/r1624a_far32d3*.json')):
    for row in json.load(open(fn)):
        pg=row['pg']; N=np.array(pg['N'],float); C=np.array(pg['cnt'],float)
        rows.append((fn,N,C))
N=np.concatenate([r[1] for r in rows]); C=np.concatenate([r[2] for r in rows])
G=len(N); print('pooled G',G)
X=[N, C[:,0], C[:,1], C[:,2], N-C[:,2]]
names=['raw','c1','pfm','anom','pf']
E=[x.mean() for x in X]
for nm,e in zip(names,E): print('EX_%s=%.1f f=%.5f'%(nm,e,e/E[0]))
ratio=lambda i: (X[i]**2).mean()/E[i]**2
for i in [1,2,3,4]: print('ratio_%s=%.6f  exc=%.6f'%(names[i],ratio(i),ratio(i)-1))
exc=ratio(0)-1
print('exc_raw=%.6f'%exc)
f=[E[i]/E[0] for i in range(5)]
M={}
for i in range(5):
    for j in range(5):
        M[(i,j)]=(X[i]*X[j]).mean()/E[0]**2
own=[M[(i,i)]-f[i]**2 for i in [1,2,3]]
cross={(1,2):2*(M[(1,2)]-f[1]*f[2]),(1,3):2*(M[(1,3)]-f[1]*f[3]),(2,3):2*(M[(2,3)]-f[2]*f[3])}
print('own',['%.6f'%x for x in own],'sum=%.6f'%sum(own))
print('cross',{k:'%.6f'%v for k,v in cross.items()},'sum=%.6f'%sum(cross.values()))
print('closure=%.3e'%(sum(own)+sum(cross.values())-exc))
print('R12=%.4f R13=%.4f R23=%.4f'%(M[(1,2)]/(f[1]*f[2]),M[(1,3)]/(f[1]*f[3]),M[(2,3)]/(f[2]*f[3])))
print('excess_pf=%.6f  Cpf=%.4f'%(ratio(4)-1,(ratio(4)-1)*math.sqrt(32)))
print('exc_an=%.6f Can=%.4f'%(ratio(3)-1,(ratio(3)-1)*math.sqrt(32)))
print('ratio_c1-1=%.6f C1d3=%.4f'%(ratio(1)-1,(ratio(1)-1)*math.sqrt(32)))
print('EX_pf=%.1f  1/EX_pf=%.3e'%(E[4],1/E[4]))
