import io
p='D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
b=open(p,'rb').read()
lines=b.split(b'\n')
for i in (1116,1117,1118):
    t=lines[i].decode('utf-8')
    print('--- line',i+1,'len',len(t)); print(t[:1400]); print()
print('total lines', len(lines), 'bytes', len(b), 'CR', b.count(b'\r'))
print('--- ledger R1621:'); print(lines[1489].decode('utf-8')[:700])
print('--- appendix R1621:'); print(lines[1998].decode('utf-8')[:400])
print('--- 1063:'); print(lines[1062].decode('utf-8')[-600:])
