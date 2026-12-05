import sys
sys.stdout.reconfigure(encoding='utf-8')
p='D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
d=open(p,'rb').read().split(b'\n')
for i,l in enumerate(d):
    s=l.decode('utf-8')
    if '增量（证据等级）' in s:
        print(i+1, len(s)); print(s[:400]); print('---')
