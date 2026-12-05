import re,sys
sys.stdout.reconfigure(encoding='utf-8')
b=open(r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md','rb').read()
print('bytes',len(b),'CR',b.count(b'\r'),'LF',b.count(b'\n'))
lines=b.split(b'\n')
print('lines',len(lines))
txt=[l.decode('utf-8') for l in lines]
titles=[t for t in txt if re.match(r'^\*\*(R\d+)（',t)]
print('titles',len(titles))
ids=[re.match(r'^\*\*(R\d+)（',t).group(1) for t in titles]
print('max',max(ids,key=lambda s:int(s[1:])),'dups',len(ids)-len(set(ids)))
for i,t in enumerate(txt):
    if t.startswith('**R1654（'): print('body line',i+1,'len',len(t),'$',t.count('$'),'pipes',t.count('|'))
    if t.startswith('| R1654 | (A4'): print('ledger line',i+1,'len',len(t),'pipes',t.count('|'))
    if t.startswith('| R1654 | 见正文'): print('appendix line',i+1,'len',len(t),'pipes',t.count('|'))
    if t.startswith('- **剩余硬步**'): print('hardstep line',i+1,'len',len(t),'$',t.count('$'),'pipes',t.count('|'),'hasR1654','R1654' in t)
print('@@ residual',b.count(b'@@'),'ctrl',sum(1 for ch in b.decode('utf-8') if ord(ch)<32 and ch!='\n'))
print('R1654 occurrences',b.count(b'R1654'))