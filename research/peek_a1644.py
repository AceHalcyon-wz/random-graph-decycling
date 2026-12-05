import io,sys
sys.stdout.reconfigure(encoding='utf-8')
p=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
b=open(p,'rb').read(); L=b.split(b'\n')
print('bytes',len(b),'lines',len(L),'CR',b.count(b'\r'))
for i in (1139,1140,1533,1534,2064,2065,1062,1063):
    t=L[i].decode('utf-8')
    print('---',i+1,'len',len(t),repr(t[:150]))
