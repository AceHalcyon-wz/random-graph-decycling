import sys
sys.stdout.reconfigure(encoding='utf-8')
raw=open(r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md','rb').read()
lines=raw.split(b'\n')
for pre in ['**R1697（','**R1698（','| R1697 | (A4','| R1698 | (A4','| R1697 | 见正文','| R1698 | 见正文']:
    p=pre.encode('utf-8'); idx=[i+1 for i,l in enumerate(lines) if l.startswith(p)]
    ln=[len(lines[i-1].decode('utf-8')) for i in idx]
    print(pre, idx, ln)
for i,l in enumerate(lines):
    if l.startswith('- **剩余硬步**'.encode('utf-8')):
        t=l.decode('utf-8'); print('hardstep line',i+1,'len',len(t)); print('tail:',t[-300:])
