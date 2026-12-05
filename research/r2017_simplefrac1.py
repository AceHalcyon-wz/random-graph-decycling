# -*- coding: utf-8 -*-
# r2017_simplefrac1.py : 简单图侧 frac1 序列与 n^{-1/4} 归一化检验
import json, math, glob
cand=['logs/r1965_msec.json','logs/r1971_sector_ext.json','logs/r1972_sector2.json','logs/r1974_cycobj_big.json']
for f in cand:
    try:
        d=json.load(open(f))
        print('==',f,type(d), (list(d.keys())[:6] if isinstance(d,dict) else len(d)))
        txt=json.dumps(d)[:400]
        print(txt)
    except Exception as ex:
        print(f,'ERR',ex)
