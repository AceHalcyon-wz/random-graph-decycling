
# -*- coding: utf-8 -*-
# r1939_d5_kernel.py : d=5 trough test (closed-form candidate exp(-lambda_AB/4)) + d=4 large-n + d=3 n=28 light
import json,sys,time
sys.stdout.reconfigure(encoding='utf-8')
src=open(r'D:/Users/15272/Desktop/AI4MATH/research/r1934_olap_hq.py',encoding='utf-8').read()
exec(src.split("if __name__=='__main__':")[0])
OUT=r'D:/Users/15272/Desktop/AI4MATH/logs/r1939_kernel.json'
pts=[(16,5,800,91016),(24,5,40,91024),(42,4,120,41042),(45,4,80,41045),(28,3,15,61028)]
for (n,d,G,seed) in pts:
    t=time.time()
    try:
        job(n,d,G,seed,500,OUT)
    except Exception as ex:
        print('FAIL',n,d,repr(ex),flush=True); continue
    print('   point done in %.0fs'%(time.time()-t), flush=True)
print('ALL DONE')
