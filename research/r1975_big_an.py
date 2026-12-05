# -*- coding: utf-8 -*-
import json,sys
sys.stdout.reconfigure(encoding='utf-8')
big=json.load(open('logs/r1974_cycobj_big.json'))
ext=json.load(open('logs/r1969_cycobj_ext.json'))
def stats(P):
    m=len(P); EX1=sum(p[1] for p in P)/m; E2=sum(p[1]*p[1] for p in P)/m; ES=sum(p[2] for p in P)/m
    return dict(R11=E2/(EX1*EX1),A=ES/(EX1*EX1),Bm1=(E2-ES)/(EX1*EX1),EX1=EX1,G=m)
print('%-3s %4s %8s %8s %8s %8s %8s %8s'%('n','G','R11','R11tr','A','B-1','jackSE_R11','C11'))
out=[]
for r in big:
    P=r['pairs']  # [X,X1,S2,K,mx]
    st=stats(P)
    m=len(P)
    # jackknife SE of R11-1
    jk=[]
    for i in range(m):
        Q=[p for j,p in enumerate(P) if j!=i]
        jk.append(stats(Q)['R11']-1)
    mean=sum(jk)/m
    se=(sum((x-mean)**2 for x in jk)*(m-1)/m)**0.5
    # trimmed: drop top-1 by X1
    Q=sorted(P,key=lambda p:-p[1])[1:]
    stt=stats(Q)
    row=dict(n=r['n'],G=m,R11=st['R11'],R11trim=stt['R11'],A=st['A'],Bm1=st['Bm1'],se=se,frac1=r['frac1'],K=r['mK'])
    out.append(row)
    print('%3d %4d %8.5f %8.5f %8.5f %+8.5f %8.5f %8.4f'%(r['n'],m,st['R11'],stt['R11'],st['A'],st['Bm1'],se,(st['R11']-1)*r['n']**0.5))
print()
print('合并 d4 序列（r1969 + r1974 前四点）:')
rows=[]
for r in ext:
    if r['d']!=4: continue
    P=r['pairs']
    st=stats([[p[0],p[0],p[1],p[2],0] for p in P])
    rows.append((r['n'],r['G'],st['R11']-1,st['A'],st['Bm1'],(st['R11']-1)*r['n']**0.5,r['mK'],r['EX1']/r['mK']))
for q in out:
    rows.append((q['n'],q['G'],q['R11']-1,q['A'],q['Bm1'],(q['R11']-1)*q['n']**0.5,q['K'],0.0))
rows.sort()
print('%3s %4s %8s %8s %8s %7s %7s'%('n','G','R11-1','A','B-1','C11','K'))
for t in rows:
    print('%3d %4d %8.5f %8.5f %+8.5f %7.4f %7.1f'%t)
json.dump(dict(big=out),open('logs/r1975_big_an.json','w'))
print('DONE')
