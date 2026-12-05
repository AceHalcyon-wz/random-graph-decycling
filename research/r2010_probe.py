# -*- coding: utf-8 -*-
import json, glob, math
files=['logs/r1934_olap_hq.json','logs/r1936_kernel.json','logs/r1945_prof.json','logs/r1939_kernel.json','logs/r1974_cycobj_big.json']
for f in files:
    try:
        d=json.load(open(f))
    except Exception as e:
        print(f,'ERR',e); continue
    print('==',f, type(d).__name__, (list(d)[:4] if isinstance(d,dict) else len(d)))
    if isinstance(d,list) and d: print('   item0 keys', list(d[0])[:14])
    if isinstance(d,dict):
        k0=list(d)[0]; print('   first key',k0,'val keys', list(d[k0])[:14] if isinstance(d[k0],dict) else d[k0])
