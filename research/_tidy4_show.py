
# -*- coding: utf-8 -*-
import io
P='随机图去环数.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
for n in [485,535,553,579,589,615,622,629,649,1288]:
    print('@@',n,'|',L[n-1])
    print()
