
# -*- coding: utf-8 -*-
import io, re, glob
base=io.open(sorted(glob.glob('logs/backups/随机图去环数.md_pre_tidy3_*.md'))[0],'r',encoding='utf-8',newline='').read()
cur=io.open('随机图去环数.md','r',encoding='utf-8',newline='').read()
BL=base.split(chr(10))
A=set(re.findall(r'R\d{3,4}(?:-[A-Za-z]+)*', base)); B=set(re.findall(r'R\d{3,4}(?:-[A-Za-z]+)*', cur))
lost=sorted(A-B)
import collections
where=collections.Counter()
samples={}
for rid in lost:
    hits=[i for i,l in enumerate(BL) if re.search(r'\b'+re.escape(rid)+r'\b', l)]
    kinds=[]
    for i in hits:
        l=BL[i]
        if l.startswith('| R') and l.count('|')==4: kinds.append('ledgerrow')
        elif l.startswith('| **H-'): kinds.append('Hrow')
        elif l.startswith('|'): kinds.append('table')
        else: kinds.append('text')
    k=tuple(sorted(set(kinds)))
    where[k]+=1
    if k not in samples: samples[k]=(rid,hits[:2],BL[hits[0]][:120] if hits else '')
for k,v in where.items(): print(k,v,samples[k])
