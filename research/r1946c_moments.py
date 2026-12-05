# -*- coding: utf-8 -*-
import json,math,glob,sys
sys.stdout.reconfigure(encoding='utf-8')
def load(pat):
    out=[]
    for f in glob.glob(pat):
        try: out+=json.load(open(f,encoding='utf-8'))
        except Exception as e: pass
    return out
recs=load('D:/Users/15272/Desktop/AI4MATH/logs/r1934_olap_hq.json')+load('D:/Users/15272/Desktop/AI4MATH/logs/r1936_kernel.json')+load('D:/Users/15272/Desktop/AI4MATH/logs/r1945_prof.json')
seen={}
for r in recs:
    if 'M' not in r or 'w' not in r: continue
    seen[(r['n'],r['d'])]=r
recs=sorted(seen.values(),key=lambda r:(r['d'],r['n']))
print('=== moments of M vs w ===')
print('%3s %2s %5s %8s %8s %7s %7s %7s %7s'%('n','d','k','ratio','Varw','VarM','VarM/Vw','skew_M','exc'))
rows=[]
for r in recs:
    n,d,k=r['n'],r['d'],r['k']
    M={int(s):v for s,v in r['M'].items()}; w={int(s):v for s,v in r['w'].items()}
    ss=sorted(set(M)|set(w))
    Sw=sum(w.values()); mu1=sum(s*w[s] for s in ss)/Sw; vw=sum((s-mu1)**2*w[s] for s in ss)/Sw
    SM=sum(M.values()); mu2=sum(s*M[s] for s in ss)/SM; vm=sum((s-mu2)**2*M[s] for s in ss)/SM
    m3=sum((s-mu2)**3*M[s] for s in ss)/SM
    exc=SM-1.0
    rows.append((n,d,k,SM,vw,vm,mu1,mu2,m3,exc))
    print('%3d %2d %5d %8.4f %8.4f %8.4f %7.4f %7.4f %7.3f %7.4f'%(n,d,k,SM,vw,vm,vm/vw,mu2-mu1,m3/(vm**1.5),exc))
# variance ratio trend
print('\nVarM/Varw by d:')
for d in (3,4):
    pts=sorted([x for x in rows if x[1]==d])
    print(' d=%d '%d+' '.join('n=%d:%.3f'%(p[0],p[5]/p[4]) for p in pts))
print('\nmu_M-mu_w by d:')
for d in (3,4):
    pts=sorted([x for x in rows if x[1]==d])
    print(' d=%d '%d+' '.join('n=%d:%+.3f'%(p[0],p[7]-p[6]) for p in pts))
