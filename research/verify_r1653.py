
import re,sys,collections
sys.stdout.reconfigure(encoding='utf-8')
MD=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
raw=open(MD,'rb').read()
print('BYTES',len(raw),'CR',raw.count(b'\r'),'LF',raw.count(b'\n'),'LINES',len(raw.split(b'\n')))
lines=raw.split(b'\n')
titles=[]
for i,l in enumerate(lines):
    s=l.decode('utf-8','replace')
    m=re.match(r'^\*\*(R\d+)（',s)
    if m: titles.append((i+1,m.group(1)))
print('TITLES',len(titles),'max',max(int(t[2:]) for _,t in titles))
c=collections.Counter(t for _,t in titles)
print('DUPES',[k for k,v in c.items() if v>1])
for i,l in enumerate(lines):
    if b'R1653' in l:
        print('  line',i+1,'len',len(l),'pipes',l.count(b'|'),'dollars',l.count(b'$'))
    if b'@@' in l: print('  BAD @@ at',i+1)
# control chars in R1653 body line
for i,l in enumerate(lines):
    if b'R1653' in l and l.count(b'|')==0:
        bad=[b for b in l if b<32 and b not in (9,)]
        print('  body line',i+1,'ctrl',bad[:5])
print('hardstep line len',len(lines[1062]),'dollars',lines[1062].count(b'$'))
