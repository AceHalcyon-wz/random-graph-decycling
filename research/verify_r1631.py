import re, sys
sys.stdout.reconfigure(encoding="utf-8")
raw=open('随机图去环数.md','rb').read(); L=raw.split(b'\n')
print('bytes',len(raw),'lines',len(L),'CR',raw.count(b'\r'))
Ts=[(i+1,l.decode('utf-8')) for i,l in enumerate(L) if re.match(r'^\*\*(R\d+)（',l.decode('utf-8'))]
ids=[int(re.match(r'^\*\*(R\d+)（',t[1]).group(1)[1:]) for t in Ts]
print('R titles',len(ids),'unique',len(set(ids)),'max',max(ids),'dup',[x for x in set(ids) if ids.count(x)>1])
print('R1631 title line',[t[0] for t in Ts if t[1].startswith('**R1631（')])
full=raw.decode('utf-8')
print('R1631 occurrences',full.count('R1631'))
print('lines containing R1631',[i+1 for i,l in enumerate(L) if b'R1631' in l])
print('@@ leftover',full.count('@@'))
for i,l in enumerate(L):
    s=l.decode('utf-8')
    if s.startswith('| R1631'):
        print('row',i+1,'pipes',s.count('|'),'len',len(s))
print('hardstep line len',len(L[1062].decode('utf-8')))
