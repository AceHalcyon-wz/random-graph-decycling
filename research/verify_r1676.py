# -*- coding: utf-8 -*-
import re,sys
sys.stdout.reconfigure(encoding='utf-8')
MD=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
raw=open(MD,'rb').read()
L=raw.split(b'\n')
print('bytes',len(raw),'LF',raw.count(b'\n'),'CR',raw.count(b'\r'),'tabs',raw.count(b'\t'))
txt=raw.decode('utf-8')
print('dollars',txt.count('$'),'even',txt.count('$')%2==0,'at',txt.count('@'),'@@',txt.count('@@'))
ctrl=[c for c in txt if ord(c)<32 and c not in '\r\n']
print('ctrl',len(ctrl))
for i,l in enumerate(L):
    s=l.decode('utf-8')
    if s.startswith('**R1676（'): print('body line',i+1,'len',len(s))
    if s.startswith('| R1676 | (A4'): print('ledger line',i+1,'len',len(s),'pipes',s.count('|'))
    if s.startswith('| R1676 | 见正文'): print('appendix line',i+1,'len',len(s),'pipes',s.count('|'))
    if s.startswith('- **剩余硬步**'): print('hardstep line',i+1,'len',len(s),'R1676 in',('R1676 推进' in s))
print('R1676 occurrences',txt.count('R1676'))
titles=re.findall(r'\*\*(R\d+)（',txt)
print('titles',len(titles),'unique',len(set(titles)),'dup',[t for t in set(titles) if titles.count(t)>1])
print('max id',max(titles,key=lambda t:int(t[1:])))
# pipes parity of all table lines? check no '@@'
print('has @@', '@@' in txt)
