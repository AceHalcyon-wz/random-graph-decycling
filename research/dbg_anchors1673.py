import io
p='D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
b=open(p,'rb').read(); lines=b.split(b'\n')
print('bytes',len(b),'lines',len(lines),'CR',b.count(b'\r'))
keys=[('body1672','**R1672（'),('led1672','| R1672 | (A4'),('led1671','| R1671 | (A4'),('app1672','| R1672 | 见正文'),('app1671','| R1671 | 见正文'),('hard','- **剩余硬步**')]
for name,k in keys:
    kb=k.encode('utf-8')
    for i,l in enumerate(lines):
        if l.startswith(kb):
            print(name,'idx0',i,'len',len(l)); print(l.decode('utf-8')[:300]); print('---')