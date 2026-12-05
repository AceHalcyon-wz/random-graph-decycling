
raw=open('随机图去环数.md','rb').read()
L=raw.split(b'\n')
print('LF lines',len(L))
for i in range(1186,1198):
    print(i+1, L[i][:120].decode('utf-8','replace'))
print('---- R1692 body (line 1189) ----')
print(L[1188][:2600].decode('utf-8','replace'))
