
import re,sys
sys.stdout.reconfigure(encoding='utf-8')
MD=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
raw=open(MD,'rb').read()
lines=raw.split(b'\n')
for i,l in enumerate(lines):
    s=l.decode('utf-8','replace')
    m=re.match(r'^\*\*(R\d+)',s)
    if m: print(i+1, m.group(1), s[:40].replace('\n',' '))
