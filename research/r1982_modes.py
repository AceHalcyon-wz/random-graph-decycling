# -*- coding: utf-8 -*-
# r1982_modes.py : 承载数向量 Y_b 的涨落主成分（相对涨落 z_b=Y_b/E Y_b）
import json,sys,math
sys.stdout.reconfigure(encoding='utf-8')
rows=json.load(open('logs/r1977_length.json'))
BINS=[[3,3],[4,4],[5,5],[6,6],[7,7],[8,8],[9,9],[10,10],[11,12],[13,16],[17,99]]
def jacobi(A,n,it=200):
    A=[row[:] for row in A]; V=[[1.0 if i==j else 0.0 for j in range(n)] for i in range(n)]
    for _ in range(it):
        # find max off-diagonal
        p=q=0; mx=0.0
        for i in range(n):
            for j in range(i+1,n):
                if abs(A[i][j])>mx: mx=abs(A[i][j]); p,q=i,j
        if mx<1e-14: break
        app,aqq,apq=A[p][p],A[q][q],A[p][q]
        th=0.5*math.atan2(2*apq,aqq-app) if (aqq-app)!=0 or apq!=0 else 0.0
        c,s=math.cos(th),math.sin(th)
        for k in range(n):
            akp,akq=A[k][p],A[k][q]
            A[k][p]=c*akp-s*akq; A[k][q]=s*akp+c*akq
        for k in range(n):
            apk,aqk=A[p][k],A[q][k]
            A[p][k]=c*apk-s*aqk; A[q][k]=s*apk+c*aqk
        for k in range(n):
            vkp,vkq=V[k][p],V[k][q]
            V[k][p]=c*vkp-s*vkq; V[k][q]=s*vkp+c*vkq
    ev=[A[i][i] for i in range(n)]
    order=sorted(range(n),key=lambda i:-ev[i])
    return [ev[i] for i in order],[[V[r][i] for r in range(n)] for i in order]
for d in (4,3):
    print('\n==== d=%d ===='%d)
    for r in [x for x in rows if x['d']==d]:
        G=r['G']
        if G<20: continue
        m=r['Y']; tot=sum(m)
        keep=[b for b in range(len(BINS)) if m[b]>0.02*tot]
        if len(keep)<3: continue
        # per-graph relative fluctuations
        Z=[[p[2][b]/m[b] for b in keep] for p in r['pairs']]
        nb=len(keep); mm=len(Z)
        mu=[sum(z[k] for z in Z)/mm for k in range(nb)]
        C=[[sum((z[i]-mu[i])*(z[j]-mu[j]) for z in Z)/(mm-1) for j in range(nb)] for i in range(nb)]
        tr=sum(C[i][i] for i in range(nb))
        ev,V=jacobi(C,nb)
        print('n=%2d G=%3d bins=%s  tr=%.4f'%(r['n'],G,[BINS[b][0] for b in keep],tr))
        for k in range(min(3,nb)):
            load=V[k]
            s=1.0 if (sum(load)/abs(sum(load)) if abs(sum(load))>1e-12 else 1.0)>0 else -1.0
            load=[x*s for x in load]
            print('   mode%d share=%.3f  load=%s'%(k+1,ev[k]/tr,' '.join('%+.2f'%x for x in load)))
print('\n-- 每个 n 的 mode1 与"总丰度 S"的相关（检验模式1是否为丰度因子）--')
for d in (4,3):
    rowsl=[x for x in rows if x['d']==d and x['G']>=20]
    if not rowsl: continue
    r=rowsl[0]
    print('d=%d (n=%d)'%(d,r['n']),'done above')
print('DONE')
