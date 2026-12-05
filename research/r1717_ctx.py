
import sys
sys.stdout.reconfigure(encoding='utf-8')
raw=open('随机图去环数.md','rb').read()
L=raw.decode('utf-8').split('\n')
i=1134
l=L[i]
for pat in ['0.2676','0.4117','0.3482','0.1280','同一批数字随之更新']:
    j=l.find(pat)
    print('pat',pat,'idx',j,'count',l.count(pat))
    if j>=0: print('   ',repr(l[max(0,j-120):j+80]))
print('---- R1648 line 1145 clause')
l2=L[1144]
j=l2.find('同一批数字')
print(repr(l2[max(0,j-260):j+60]))
