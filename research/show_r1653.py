
import sys
sys.stdout.reconfigure(encoding='utf-8')
MD=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
lines=open(MD,'rb').read().split(b'\n')
print('--- body 1150 head ---')
print(lines[1149].decode('utf-8')[:520])
print('--- body 1150 tail ---')
print(lines[1149].decode('utf-8')[-320:])
print('--- ledger 1554 ---')
print(lines[1553].decode('utf-8')[:420])
print('--- appendix 2095 ---')
print(lines[2094].decode('utf-8'))
print('--- hardstep tail ---')
print(lines[1062].decode('utf-8')[-300:])
