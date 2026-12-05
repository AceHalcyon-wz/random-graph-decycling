import re,sys
sys.stdout.reconfigure(encoding='utf-8')
MD='随机图去环数.md'
b=open(MD,'rb').read(); L=b.split(b'\n')
print('BYTES',len(b),'LINES',len(L),'CR',b.count(b'\r'),'LF',b.count(b'\n'))
titles=[]
for i,l in enumerate(L):
    if not l.startswith(b'**R'): continue
    t=l.decode('utf-8')
    m=re.match(r'^\*\*(R\d+)（',t)
    if m: titles.append((m.group(1),i+1))
print('titles',len(titles),'dups',len(titles)-len(set(x[0] for x in titles)),'max',max(x[0] for x in titles))
occ=[i+1 for i,l in enumerate(L) if b'R1655' in l]
print('R1655 at lines',occ,'count',len(occ))
for i in occ:
    t=L[i-1].decode('utf-8')
    print(' line',i,'len',len(t),'dollars',t.count('$'),'pipes',t.count('|'),'at2',t.count('@@'),'ctrl',sum(1 for ch in t if ord(ch)<32))
print('@@@ residual bytes',b.count(b'@@@'))
