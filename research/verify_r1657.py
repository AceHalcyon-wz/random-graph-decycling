# -*- coding: utf-8 -*-
import re, sys
sys.stdout.reconfigure(encoding='utf-8')
MD='随机图去环数.md'
raw=open(MD,'rb').read()
lines=raw.split(b'\n')
print('bytes',len(raw),'lines',len(lines),'CR',raw.count(b'\r'),'LF',raw.count(b'\n'))
titles=[]
for i,l in enumerate(lines):
    if l.startswith(b'**R'):
        t=l.decode('utf-8','replace')
        m=re.match(r'\*\*(R\d+)（',t)
        if m: titles.append((i+1,m.group(1)))
print('body titles',len(titles),'unique',len(set(t for _,t in titles)))
nums=[int(t[1:]) for _,t in titles]
print('max',max(nums),'dups',[t for t in set(t for _,t in titles) if [x for _,x in titles].count(t)>1])
occ=[i+1 for i,l in enumerate(lines) if b'R1657' in l]
print('R1657 occurrences(lines)',occ)
for i in occ:
    t=lines[i-1].decode('utf-8','replace')
    print(' line',i,'len',len(t),'dollars',t.count('$'),'pipes',t.count('|'),'|',t[:60])
print('@@ residue',raw.count(b'@@'))
bod=lines[1152].decode('utf-8','replace')
ctrl=[c for c in bod if ord(c)<32]
print('body ctrl',len(ctrl))
print('body starts', bod[:30])
print('dollar even in body', bod.count('$')%2==0)
# table check
import subprocess
print(subprocess.run([sys.executable,'research/check_tables.py'],capture_output=True,text=True).stdout[-600:])
