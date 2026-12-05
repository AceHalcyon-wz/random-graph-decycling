# -*- coding: utf-8 -*-
import io, shutil, time
P='随机图去环数.md'
shutil.copy2(P,'logs/backups/随机图去环数.md_pre_r1563b_%s.md'%time.strftime('%Y%m%d_%H%M%S'))
s=io.open(P,'r',encoding='utf-8',newline='').read()
reps=[
 ('在边界 $m=2n-4$ 上 $119/119$ 零失配','在边界 $m=2n-4$ 上 $149/149$ 零失配（$n=5..10$：$119$ 例 $n\le8$ $+$ $19$ 例 $n=9$ $+$ $11$ 例 $n=10$）'),
 ('边界随机 $299$ 图（$n=5..8$，$m=2n-4$，无终端-终端边）$\Delta$ 全 $0$','边界随机 $336$ 图（$n=5..10$，$m=2n-4$，无终端-终端边）$\Delta$ 全 $0$'),
 ('（$119/119$）$\Longrightarrow$ GAP-60','（$149/149$，$n\le10$）$\Longrightarrow$ GAP-60'),
 ('（$m=2n-4$ 上 $119/119$）','（$m=2n-4$ 上 $149/149$，$n\le10$）'),
 ('边界 $299$ 图 $\Delta\equiv0$','边界 $336$ 图（$n\le10$）$\Delta\equiv0$'),
 ('$782$ 判决 $+$ $119$ 剥离门零失配','$782$ 判决 $+$ $149$ 剥离门零失配'),
]
n=0
for a,b in reps:
    if a in s: s=s.replace(a,b); n+=1
io.open(P,'w',encoding='utf-8',newline='').write(s)
L=s.split('\n')
print('reps applied',n,'lines',len(L),'bytes',len(s.encode()))
print('tabs',sum(1 for l in L if chr(9) in l),'cr',sum(1 for l in L if chr(13) in l),'odd$',sum(1 for l in L if l.count('$')%2))

