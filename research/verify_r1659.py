# -*- coding: utf-8 -*-
import re, sys
sys.stdout.reconfigure(encoding='utf-8')
raw=open('随机图去环数.md','rb').read(); lines=raw.split(b'\n')
print('bytes',len(raw),'lines',len(lines),'CR',raw.count(b'\r'),'LF',raw.count(b'\n'))
titles=[]
for i,l in enumerate(lines):
    if l.startswith(b'**R'):
        t=l.decode('utf-8','replace'); m=re.match(r'\*\*(R\d+)（',t)
        if m: titles.append((i+1,m.group(1)))
print('body titles',len(titles),'unique',len(set(t for _,t in titles)),'max',max(int(t[1:]) for _,t in titles))
for i,l in enumerate(lines):
    if b'R1659' in l:
        t=l.decode('utf-8','replace')
        print(' line',i+1,'len',len(t),'$',t.count('$'),'pipes',t.count('|'),'ctrl',sum(1 for c in t if ord(c)<32),'::',t[:44])
print('@@ residue',raw.count(b'@@'))
