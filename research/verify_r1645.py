import re,sys,glob,os
sys.stdout.reconfigure(encoding='utf-8')
MD=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
raw=open(MD,'rb').read(); L=raw.split(b'\n')
print('bytes',len(raw),'lines',len(L),'CR',raw.count(b'\r'))
titles=[]; 
for i,l in enumerate(L):
    t=l.decode('utf-8')
    m=re.match(r'^\*\*(R\d+)（',t)
    if m: titles.append((m.group(1),i+1,len(t)))
print('titles',len(titles),'dup',len(titles)-len(set(x[0] for x in titles)),'max',max(x[0] for x in titles))
print('last three',titles[-3:])
hits=[i+1 for i,l in enumerate(L) if b'R1645' in l]
print('R1645 at lines',hits)
for ln in hits:
    t=L[ln-1].decode('utf-8')
    print('  line',ln,'len',len(t),'pipes',t.count('|'),'dollars',t.count('$'),'ctrl',sum(1 for c in t if ord(c)<32))
# find body line
for i,l in enumerate(L):
    if l.startswith('**R1645（'.encode('utf-8')):
        t=l.decode('utf-8'); print('BODY line',i+1,'len',len(t),'$',t.count('$'))
    if l.startswith('| R1645 | (A4)'.encode('utf-8')):
        t=l.decode('utf-8'); print('LEDGER line',i+1,'pipes',t.count('|'),'$',t.count('$'))
    if l.startswith('| R1645 | 见正文'.encode('utf-8')):
        t=l.decode('utf-8'); print('APPENDIX line',i+1,'pipes',t.count('|'),'$',t.count('$'))
hs=[i for i,l in enumerate(L) if l.startswith('- **剩余硬步**'.encode('utf-8'))][0]
print('HARDSTEP line',hs+1,'len',len(L[hs].decode('utf-8')))
print('residual @@',raw.count(b'@@'))
