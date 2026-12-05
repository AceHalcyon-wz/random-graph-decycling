# -*- coding: utf-8 -*-
import json,math,glob,sys
sys.stdout.reconfigure(encoding='utf-8')
def load(pat):
    out=[]
    for f in glob.glob(pat):
        try: out+=json.load(open(f,encoding='utf-8'))
        except Exception: pass
    return out
simple=load('D:/Users/15272/Desktop/AI4MATH/logs/r1934_olap_hq.json')+load('D:/Users/15272/Desktop/AI4MATH/logs/r1936_kernel.json')+load('D:/Users/15272/Desktop/AI4MATH/logs/r1945_prof.json')
seen={}
for r in simple:
    if 'M' in r and 'w' in r: seen[(r['n'],r['d'])]=r
simple=sorted(seen.values(),key=lambda r:(r['d'],r['n']))
cm=json.load(open('D:/Users/15272/Desktop/AI4MATH/logs/r1937b_cm_olap.json',encoding='utf-8'))
def wing(r):
    n,d,k=r['n'],r['d'],r['k']
    M={int(s):v for s,v in r['M'].items()}; w={int(s):v for s,v in r['w'].items()}
    ss=[s for s in sorted(set(M)|set(w)) if w[s]>1e-13]
    mu=sum(s*w[s] for s in ss)/sum(w[s] for s in ss); vw=sum((s-mu)**2*w[s] for s in ss)/sum(w[s] for s in ss); sd=math.sqrt(vw)
    ctr=sum(M[s] for s in ss if M[s]<w[s]); wng=sum(M[s] for s in ss if M[s]>=w[s])
    w2=sum(M[s] for s in ss if abs((s-mu)/sd)>2.0); w3=sum(M[s] for s in ss if abs((s-mu)/sd)>3.0)
    nb_c=sum(1 for s in ss if M[s]<w[s]); nb_w=sum(1 for s in ss if M[s]>=w[s])
    return dict(n=n,d=d,k=k,ratio=sum(M[s] for s in ss),ctr=ctr,wng=wng,w2=w2,w3=w3,nbc=nb_c,nbw=nb_w,tot=sum(M[s] for s in ss))
print('%3s %2s %7s %7s %7s %7s %7s %5s %5s'%('n','d','ratio','ctr','wing','w|t|>2','w|t|>3','bc','bw'))
rows=[]
for r in simple:
    x=wing(r); rows.append(x)
    print('%3d %2d %7.4f %7.4f %7.4f %7.4f %7.4f %5d %5d'%(x['n'],x['d'],x['ratio'],x['ctr'],x['wng'],x['w2'],x['w3'],x['nbc'],x['nbw']))
print('--- CM')
for r in cm:
    x=wing(r); rows.append(x)
    print('%3d %2d %7.4f %7.4f %7.4f %7.4f %7.4f %5d %5d'%(x['n'],x['d'],x['ratio'],x['ctr'],x['wng'],x['w2'],x['w3'],x['nbc'],x['nbw']))
import statistics as st
for d in (3,4):
    xs=[x for x in rows if x['d']==d and x['n']>=12 and x['ratio']<2.2 and x['k'] in (2*r['n']//3 if False else x['k'] for r in [x])]
print()
for tag,sel in (('simple',[x for x in rows if x['ratio']<1.1]),('CM',[x for x in rows if x['ratio']>1.1])):
    for d in (3,4):
        xs=[x for x in sel if x['d']==d]
        if not xs: continue
        print('%6s d=%d: wing mean %.4f (range %.4f-%.4f)  ctr mean %.4f  wing/ctr %.2f  |t|>2 %.4f'%(tag,d,st.mean([x['wng'] for x in xs]),min(x['wng'] for x in xs),max(x['wng'] for x in xs),st.mean([x['ctr'] for x in xs]),st.mean([x['wng'] for x in xs])/abs(st.mean([x['ctr'] for x in xs])),st.mean([x['w2'] for x in xs])))
json.dump(rows,open('D:/Users/15272/Desktop/AI4MATH/logs/r1953_wing.json','w'),default=float)
