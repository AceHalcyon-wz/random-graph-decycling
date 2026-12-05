import re, sys
sys.stdout.reconfigure(encoding='utf-8')
raw=open('随机图去环数.md','rb').read()
L=raw.split(b'\n')
print('bytes',len(raw),'lines',len(L),'CR',raw.count(b'\r'))
txt=raw.decode('utf-8')
titles=re.findall(r'^\*\*(R\d+)（',txt,re.M)
print('body R titles',len(titles),'unique',len(set(titles)),'max',max(int(t[1:]) for t in titles))
print('R1637 occurrences',txt.count('R1637'))
for tag in ('§9.5','台帐'): pass
# locate R1637 rows
for i,l in enumerate(L):
    s=l.decode('utf-8')
    if s.startswith('**R1637（') or s.startswith('| R1637 |'):
        print('line',i+1,'len',len(s),'pipes',s.count('|'))
print('@@ residue',txt.count('@@'))
b=[l for l in L if l.decode('utf-8').startswith('**R1637（')][0].decode('utf-8')
print('body $ count',b.count('$'),'even',b.count('$')%2==0)
bad=[c for c in b if ord(c)<32]
print('control chars in body',[(hex(ord(c))) for c in bad])
hs=[l for l in L if l.decode('utf-8').startswith('- **剩余硬步**')][0].decode('utf-8')
print('hardstep len',len(hs))
print('hardstep tail',hs[-160:])
