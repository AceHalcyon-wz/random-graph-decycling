import sys
sys.stdout.reconfigure(encoding='utf-8')
p='D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
d=open(p,'rb').read().split(b'\n')
print('LF',len(d))
for i in (1192,1193,1639,2223):
    print('--- line',i+1,'---')
    print(d[i].decode('utf-8')[:800])
