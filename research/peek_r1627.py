
import sys
sys.stdout.reconfigure(encoding='utf-8')
b=open('随机图去环数.md','rb').read()
L=b.split(b'\n')
for i in (1123,1500,2014):
    t=L[i-1].decode('utf-8')
    print('--- line',i,'len',len(t))
    print(t[:1600])
print('--- line1063 tail')
print(L[1062].decode('utf-8')[-300:])
print('--- counts: R1626',b.count(b'R1626'))
