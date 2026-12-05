# -*- coding: utf-8 -*-
# r2037_exact_big.py : 精确结构求和（更大 n；逐个点落盘）
import sys,time,json
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,r'D:/Users/15272/Desktop/AI4MATH/research')
exec(open(r'D:/Users/15272/Desktop/AI4MATH/research/r2035_exact2.py',encoding='utf-8').read().split("if __name__=='__main__':")[0])
OUT=r'D:/Users/15272/Desktop/AI4MATH/logs/r2037_exact_big.json'
res=[]
for (n,d) in [(9,4),(12,3),(12,4)]:
    print('=== n=%d d=%d'%(n,d),flush=True)
    t0=time.time()
    try:
        tot,parts=exact_pf2(n,d,jsonpath=None)
        dt=time.time()-t0
        EX=parts[-1]['contrib']  # 对角项 s=k 即 E X_pf
        print('EXACT n=%d d=%d  EX=%.8f EX2=%.8f ratio=%.6f  secs=%.1f'%(n,d,EX,tot,tot/(EX*EX),dt),flush=True)
        rec=dict(n=n,d=d,EX=EX,EX2=tot,ratio=tot/(EX*EX),parts=parts,secs=dt)
        res.append(rec); json.dump(res,open(OUT,'w',encoding='utf-8'))
    except Exception as ex:
        print('FAIL n=%d d=%d : %r  secs=%.1f'%(n,d,ex,time.time()-t0),flush=True)
