import sys
sys.stdout.reconfigure(encoding='utf-8')
L=open('随机图去环数.md','rb').read().split(b'\n')
b=L[1123].decode('utf-8')
i=b.find('(ii)')
print(b[i:i+1500])
