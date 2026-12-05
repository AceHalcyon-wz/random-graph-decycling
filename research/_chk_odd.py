import io
s=io.open('随机图去环数.md','r',encoding='utf-8',newline='').read()
lines=s.split('\n')
bad=[(i+1,L) for i,L in enumerate(lines) if L.count('$')%2==1]
print('count',len(bad))
for n,L in bad:
    print(n, len(L), L[:150].replace(chr(10),' '))