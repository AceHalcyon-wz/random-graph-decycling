import re,sys
sys.stdout.reconfigure(encoding='utf-8')
raw=open(r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md','rb').read()
lines=raw.split(b'\n')
print('bytes',len(raw),'lines',len(lines),'CR',raw.count(b'\r'))
titles=[]
for i,l in enumerate(lines):
    t=l.decode('utf-8','replace')
    m=re.match(r'^\*\*(R\d+)（',t)
    if m: titles.append((int(m.group(1)[1:]),i+1))
print('titles',len(titles),'unique',len(set(t[0] for t in titles)),'max',max(t[0] for t in titles))
print('last3',titles[-3:])
for i,l in enumerate(lines):
    if b'R1638' in l:
        t=l.decode('utf-8','replace')
        print('  occ line',i+1,'len',len(t),'pipes',t.count('|'),'$',t.count('$'))
body=[l for l in lines if l.decode('utf-8','replace').startswith('**R1638（')][0].decode('utf-8')
print('body len',len(body),'$ parity',body.count('$')%2,'control chars',sum(1 for ch in body if ord(ch)<9 or 13<ord(ch)<32))
print('body head',body[:120])
print('body tail',body[-160:])
led=[l for l in lines if l.decode('utf-8','replace').startswith('| R1638 | (A4)')][0].decode('utf-8')
app=[l for l in lines if l.decode('utf-8','replace').startswith('| R1638 | 见正文')][0].decode('utf-8')
print('ledger len',len(led),'pipes',led.count('|'),'$',led.count('$'))
print('appendix len',len(app),'pipes',app.count('|'))
hard=[l for l in lines if l.decode('utf-8','replace').startswith('- **剩余硬步**')][0].decode('utf-8')
print('hardstep len',len(hard),'R1638 in hardstep','R1638' in hard)
print('leftover @@',raw.count(b'@@'))
