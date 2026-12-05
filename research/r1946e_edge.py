# -*- coding: utf-8 -*-
import json,glob,sys,math
sys.stdout.reconfigure(encoding='utf-8')
recs=[]
for f in ['logs/r1934_olap_hq.json','logs/r1936_kernel.json','logs/r1945_prof.json']:
    try: recs+=json.load(open(f,encoding='utf-8'))
    except Exception as e: print('skip',f,e)
seen={}
for r in recs:
    if 'M' in r and 'w' in r: seen[(r['n'],r['d'])]=r
for (n,d) in sorted(seen):
    if d!=4 or n<30: continue
    r=seen[(n,d)]; k=r['k']
    M={int(s):v for s,v in r['M'].items()}; w={int(s):v for s,v in r['w'].items()}
    print('\n=== n=%d d=%d k=%d EX=%.1f ratio=%.5f ==='%(n,d,k,r['EX'],r['ratio']))
    ss=sorted(set(M)|set(w))
    tot=0.0
    for s in ss:
        ww=w.get(s,0.0); mm=M.get(s,0.0); dl=mm-ww; tot+=dl
        if abs(dl)>1e-4 or s>k-8:
            print('  s=%2d j=%2d w=%.3e M=%.4e p=%.3g d=%+.4f'%(s,k-s,ww,mm,(mm/ww if ww>0 else float('nan')),dl))
    print('  sum d = %+.5f'%tot)
