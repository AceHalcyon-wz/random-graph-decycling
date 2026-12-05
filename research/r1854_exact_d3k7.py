# -*- coding: utf-8 -*-
import sys, json, math, time
from collections import Counter
sys.stdout.reconfigure(encoding='utf-8')
exec(open('research/r1852_exact.py',encoding='utf-8').read().split("out={}")[0])
t=time.time()
r=run(7,3)
r['sec']=time.time()-t
json.dump({'3_7':r},open('logs/r1854_exact_d3k7.json','w'),ensure_ascii=False,indent=1)
print('d=3 k=7 nq=%d nmatch=%d hist=%s ELD=%.6f (%.0fs)'%(r['nq'],r['nmatch'],
  [round(x,6) for x in r['hist_u']],r['ELD'],r['sec']))
