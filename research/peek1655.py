import io
p='随机图去环数.md'
b=open(p,'rb').read(); L=b.split(b'\n')
print('BYTES',len(b),'LINES',len(L))
for i in (1063,1151,1556,2098):
    t=L[i-1].decode('utf-8')
    print('---',i,'len',len(t))
    print(t[:300])
