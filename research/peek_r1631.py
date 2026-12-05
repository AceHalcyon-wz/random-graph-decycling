import sys,io
sys.stdout.reconfigure(encoding='utf-8')
p='随机图去环数.md'
b=open(p,'rb').read()
lines=b.split(b'\n')
print('bytes',len(b),'lines',len(lines),'CR',b.count(b'\r'))
for i in (1126,1127,1507,1508,2025,2026):
    t=lines[i-1].decode('utf-8')
    print('--- line',i,'len',len(t))
    print(t[:300])
t=lines[1062].decode('utf-8'); print('--- 1063 len',len(t)); print(t[-260:])