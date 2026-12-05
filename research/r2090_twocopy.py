
import json,math,sys
sys.stdout.reconfigure(encoding='utf-8')
def C(n,r):
    return math.comb(n,r) if 0<=r<=n else 0
D=json.load(open('logs/r2049_ovl.json',encoding='utf-8'))
simple={}
for z in D:
    simple['%d_%d'%(z['d'],z['n'])]={'n':z['n'],'d':z['d'],'k':z['k'],'EX':z['pf']['EX'],'EX2':z['pf']['EX2'],'EN':{int(a):b for a,b in z['pf']['prof'].items()}}
simple['3_4']={'n':4,'d':3,'k':3,'EX':4.0,'EX2':16.0,'EN':{2:12.0,3:4.0}}
simple['4_6']={'n':6,'d':4,'k':4,'EX':3.0,'EX2':9.0,'EN':{2:6.0,4:3.0}}
CMF={'3_4':'logs/r2035_exact2_4_3.json','4_6':'logs/r2035_exact2_6_4.json','3_8':'logs/r2035_exact2_8_3.json','4_9':'logs/r2037_exact_big.json'}
EXCM={'3_4':2.8051948051948052,'4_6':2.097729434383089,'3_8':9.705845641772415,'4_9':3.2536764270381573}
res={}
for key in ['3_4','4_6','3_8','4_9']:
    z=simple[key];n=z['n'];d=z['d'];k=z['k'];EX=z['EX'];EX2=z['EX2']
    raw=json.load(open(CMF[key],encoding='utf-8'))
    cz=raw[0] if isinstance(raw,list) else raw
    parts=cz['parts']; exc=EXCM[key]; EXm2=exc*exc
    rows=[]
    for s in range(max(0,2*k-n),k+1):
        w=C(k,s)*C(n-k,k-s)/C(n,k)
        sh_cm=next((p['contrib'] for p in parts if p['s']==s),0.0)/EXm2
        sh_sm=z['EN'].get(s,0.0)/(EX*EX)
        rows.append(dict(s=s,w=w,sh_cm=sh_cm,sh_sm=sh_sm,exc_cm=sh_cm-w,exc_sm=sh_sm-w,pcm=sh_cm/w,psm=sh_sm/w,psi=(sh_sm/sh_cm) if sh_cm>0 else 0.0))
    ratio_sm=EX2/(EX*EX); ratio_cm=cz['EX2']/EXm2
    rs=sum(r['exc_sm'] for r in rows); rc=sum(r['exc_cm'] for r in rows)
    res[key]=dict(n=n,d=d,k=k,EX=EX,EXcm=exc,ratio_sm=ratio_sm,ratio_cm=ratio_cm,Lam=ratio_sm/ratio_cm,rows=rows)
    print('== %s n=%d d=%d k=%d  ratio_sm=%.6f ratio_cm=%.6f Lam=%.4f'%(key,n,d,k,ratio_sm,ratio_cm,ratio_sm/ratio_cm))
    for r in rows:
        print('   s=%d w=%.4f  p_cm=%.4f p_sm=%.4f  psi=%.4f  exc_cm=%+.4f exc_sm=%+.4f'%(r['s'],r['w'],r['pcm'],r['psm'],r['psi'],r['exc_cm'],r['exc_sm']))
    assert abs(rs-(ratio_sm-1))<1e-12 and abs(rc-(ratio_cm-1))<1e-12,(rs,rc)
json.dump(res,open('logs/r2090_twocopy.json','w',encoding='utf-8'),indent=1)
print('saved')
