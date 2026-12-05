import json,glob,sys
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
D={}
for pat in ['logs/r1626g_n*.json','logs/r1627b_d4_n48s*.json','logs/r1627b_d4_n51s*.json']:
    for p in sorted(glob.glob(pat)):
        try: r=json.load(open(p))
        except Exception: continue
        if (r.get('d') or 4)!=4: continue
        D.setdefault(r['n'],[]).extend(r['rows'])
def pc(a,b,c):
    # partial corr of a,b given c
    def res(y,x):
        M=np.column_stack([np.ones(len(x)),x]); bb,_,_,_=np.linalg.lstsq(M,y,rcond=None); return y-M@bb
    return float(np.corrcoef(res(a,c),res(b,c))[0,1])
print('%-3s %5s %8s %8s %8s %8s %8s %8s %8s'%('n','G','c34','c35','c45','mT3','mT4','mT5','corrT3T4'))
for n in sorted(D):
    v=D[n]
    t3=np.array([r['T3'] for r in v],float); t4=np.array([r['T4'] for r in v],float); t5=np.array([r['T5'] for r in v],float)
    lp=np.log(np.array([r['X_pf'] for r in v],float)/np.array([r['X_raw'] for r in v],float))
    print('%-3d %5d %8.3f %8.3f %8.3f %8.3f %8.2f %8.2f %9.3f'%(n,len(v),np.corrcoef(t3,t4)[0,1],np.corrcoef(t3,t5)[0,1],np.corrcoef(t4,t5)[0,1],t3.mean(),t4.mean(),t5.mean(),np.corrcoef(t3,t4)[0,1]))
    print('     partial: lp~T4|T3 %.3f   lp~T3|T4 %.3f   lraw~T4|T3 %.3f'%(pc(lp,t4,t3),pc(lp,t3,t4),pc(np.log(np.array([r['X_raw'] for r in v],float)),t4,t3)))
