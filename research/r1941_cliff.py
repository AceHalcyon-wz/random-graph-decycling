# -*- coding: utf-8 -*-
# r1941_cliff.py : first-moment cliff test  h(d)=H(b(d))-r_inf(d): h(5)=0.0592, h(6)=-0.2003
import json,sys,time
sys.stdout.reconfigure(encoding='utf-8')
src=open(r'D:/Users/15272/Desktop/AI4MATH/research/r1934_olap_hq.py',encoding='utf-8').read()
exec(src.split("if __name__=='__main__':")[0])
OUT=r'D:/Users/15272/Desktop/AI4MATH/logs/r1941_cliff.json'
pts=[(24,6,300,101024),(30,6,200,101030),(32,5,200,101032),(40,5,100,101040),(24,6,100,111024)]
for (n,d,G,seed) in pts:
    t=time.time()
    try:
        job(n,d,G,seed,500,OUT)
    except Exception as ex:
        print('FAIL',n,d,repr(ex),flush=True); continue
    print('   point done in %.0fs'%(time.time()-t), flush=True)
print('ALL DONE')
