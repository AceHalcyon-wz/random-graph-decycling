
# -*- coding: utf-8 -*-
# r1936_kernel_ext.py : d=3 kernel profile (n=24,28) + d=4 larger n (42,45,48)
import json,sys,time
sys.stdout.reconfigure(encoding='utf-8')
src=open(r'D:/Users/15272/Desktop/AI4MATH/research/r1934_olap_hq.py',encoding='utf-8').read()
exec(src.split("if __name__=='__main__':")[0])
OUT=r'D:/Users/15272/Desktop/AI4MATH/logs/r1936_kernel.json'
pts=[(24,3,150,61024),(28,3,80,61028),(42,4,120,41042),(45,4,80,41045),(48,4,50,41048)]
for (n,d,G,seed) in pts:
    t=time.time()
    try:
        job(n,d,G,seed,500,OUT)
    except Exception as ex:
        print('FAIL',n,d,repr(ex),flush=True); continue
    print('   point done in %.0fs'%(time.time()-t), flush=True)
print('ALL DONE')
