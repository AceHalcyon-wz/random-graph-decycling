# -*- coding: utf-8 -*-
# r1966_analyze.py : 读数 r1965_msec.json -> 扇区亚比率、ratio-1 分解、环保持份额
import json,sys,math
sys.stdout.reconfigure(encoding='utf-8')
M=json.load(open('logs/r1965_msec.json'))
print('%-4s %-2s %3s %4s %9s %9s %8s %8s %8s %8s %8s %8s'%('n','d','k','G','EX','EX1','ex1%','R11','rho_x','Rmm','ex11','ex_total'))
rows=[]
for r in M:
    EX=r['EX']; EX1=r['EX1']; EXm=EX-EX1
    sec=r['sectors']; G=r['G']
    A=sec.get('1-1',0)/G; B12=sec.get('1-2',0)/G; C=sec.get('2-2',0)/G
    EX2=(A+2*B12+C)
    ratio=EX2/(EX*EX)
    R11=A/(EX1*EX1) if EX1>0 else float('nan')
    rho_x=B12/(EX1*EXm) if EXm>0 else float('nan')
    Rmm=C/(EXm*EXm) if EXm>0 else float('nan')
    ex11=(A-EX1*EX1)/(EX*EX); ex12=(2*B12-2*EX1*EXm)/(EX*EX); ex22=(C-EXm*EXm)/(EX*EX)
    rows.append(dict(n=r['n'],d=r['d'],k=r['k'],G=G,EX=EX,EX1=EX1,EXm=EXm,A=A,B=B12,C=C,ratio=ratio,
                     R11=R11,rho_x=rho_x,Rmm=Rmm,ex11=ex11,ex12=ex12,ex22=ex22,ex_tot=ratio-1))
    print('%-4d %-2d %3d %4d %9.2f %9.2f %8.1f %8.4f %8.3f %8.3f %+8.4f %+8.4f'%(
        r['n'],r['d'],r['k'],G,EX,EX1,100*EX1/EX,R11,rho_x,Rmm,ex11,ratio-1))
print()
print('== ratio-1 三段分解（ex11+ex12+ex22 应等于 ex_tot）==')
for q in rows:
    print('n=%2d d=%d  ex11=%+0.5f ex12=%+0.5f ex22=%+0.5f sum=%+0.5f tot=%+0.5f'%(
        q['n'],q['d'],q['ex11'],q['ex12'],q['ex22'],q['ex11']+q['ex12']+q['ex22'],q['ex_tot']))
print()
print('== 环保持份额（离对角 (1,1) 对中，两侧环都完整落在交集内的比例）==')
for r in M:
    G=r['G']; k=r['k']; EX1=r['EX1']
    tot_pairs=sum(v for key,v in r['cyc'].items() if key.startswith('D_'))
    # 离对角 (1,1) 对的总数
    off11=r['sectors'].get('1-1',0)-tot_pairs
    both=0; one=0; none=0; ssum={}
    for key,v in r['cyc'].items():
        if key.startswith('D_'): continue
        f1,f2,s=key.split('_'); s=int(s)
        if f1=='1' and f2=='1': both+=v; ssum['both']=ssum.get('both',0)+s*v
        elif f1=='1' or f2=='1': one+=v
        else: none+=v
    den=off11 if off11>0 else 1
    mb=ssum.get('both',0)/max(1,both)
    print('n=%2d d=%d  off11=%9d  both=%9d (%.3f)  one=%9d (%.3f)  none=%9d (%.3f)  <s|both>=%.1f  k=%d'%(
        r['n'],r['d'],off11,both,both/den,one,one/den,none,none/den,mb,k))
print()
print('== 环长律拟合 mean l = a n^b ==')
L={4:[(12,4.23),(15,4.52),(18,4.80),(21,5.09),(24,5.37)],3:[(12,4.64),(16,5.23),(20,5.73),(24,6.04)]}
for d,pts in L.items():
    xs=[math.log(n) for n,_ in pts]; ys=[math.log(v) for _,v in pts]
    mx=sum(xs)/len(xs); my=sum(ys)/len(ys)
    b=sum((x-mx)*(y-my) for x,y in zip(xs,ys))/sum((x-mx)**2 for x in xs)
    a=math.exp(my-b*mx)
    res=[v-a*n**b for n,v in pts]
    print('d=%d  ell=%.3f n^%.3f   residuals=%s'%(d,a,b,['%+.2f'%t for t in res]))
