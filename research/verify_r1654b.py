import re,sys
sys.stdout.reconfigure(encoding='utf-8')
b=open(r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md','rb').read()
print('bytes',len(b),'CR',b.count(b'\r'),'LF',b.count(b'\n'),'lines',len(b.split(b'\n')))
txt=[l.decode('utf-8') for l in b.split(b'\n')]
pat=re.compile(r'^\*\*(R\d+)（')
ids=[pat.match(t).group(1) for t in txt if pat.match(t)]
print('titles',len(ids),'max',max(ids,key=lambda s:int(s[1:])),'dups',len(ids)-len(set(ids)))
for i,t in enumerate(txt):
    if t.startswith('**R1653（'):
        print('R1653 body line',i+1,'len',len(t),'dollars',t.count('$'),'pipes',t.count('|'),'hasR1654','R1654' in t)
    if t.startswith('**R1654（'):
        print('R1654 body line',i+1,'len',len(t),'dollars',t.count('$'),'pipes',t.count('|'))
    if t.startswith('| R1654'):
        print('R1654 table line',i+1,'pipes',t.count('|'),'len',len(t))
print('R1654 occurrences',b.count(b'R1654'),'@@',b.count(b'@@'))
