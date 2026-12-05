# -*- coding: utf-8 -*-
import json,glob,sys,math
sys.stdout.reconfigure(encoding='utf-8')
for f in glob.glob('D:/Users/15272/Desktop/AI4MATH/logs/r1937*.json'):
    try:
        d=json.load(open(f,encoding='utf-8'))
        print(f.split('/')[-1], type(d), len(d) if hasattr(d,'__len__') else '')
        r=d[0] if isinstance(d,list) else d
        print('  keys',list(r.keys())[:20])
    except Exception as e: print(f,'ERR',e)
