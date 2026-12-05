# -*- coding: utf-8 -*-
import io, os, shutil, time
P='随机图去环数.md'
BASE=os.path.dirname(os.path.abspath(__file__)); os.chdir(os.path.dirname(BASE))
bak='logs/backups/随机图去环数.md_pre_r1553a_%s.md'%time.strftime('%Y%m%d_%H%M%S')
os.makedirs('logs/backups',exist_ok=True); shutil.copy2(P,bak)
lines=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
def find(pred,tag):
    idx=[i for i,l in enumerate(lines) if pred(l)]
    assert len(idx)==1,(tag,len(idx))
    return idx[0]
iE=find(lambda l:l.startswith("**R1551-E''"),'e2')
lines[iE+1:iE+1]=['',r'''**R1553-A（第一阶的初值统计，COMPUTATIONALLY_VERIFIED）** 顶阶恒等相消（R1551-E）后继续查第一阶：$n=5$ 全枚举 $766$ 图（含终端的连通图，$m\le12$）中 **$\deg R\in\{0,3,5\}$**（$176$ 图为 $R\equiv0$、$26$ 图 $\deg=3$、$564$ 图 $\deg=5$），**$[t^{2n-5}]R=[t^5]R\ge0$ 无一负**（取值为 $0$ 者 $202$ 个，其余为 $\{2,3,4,8,11,15,16,23,27,\dots\}$）；$n=6$ 随机 $120$ 图 $\deg R\in\{0,5,7\}$、$[t^7]R\ge0$ 零负（$26$ 个为 $0$）；$n=7$ 随机 $120$ 图 $\deg R\in\{0,5,7,9\}$、$[t^9]R\ge0$ 零负（$39$ 个为 $0$）（脚本 r1553a_top1.py、数据 r1553a_top1.json）。两条结构事实：(i) **$\deg R$ 恒为奇数，或 $R\equiv0$**（$t^{2n-4}$ 被恒等式吃掉，$t^{2n-6}$ 也从未成为首项）；(ii) 第一阶 $[t^{2n-5}]R$ 至今无非负性反例，可作 GAP-73 的首个可攻目标。''']
iG=find(lambda l:l.startswith('| GAP-73 |'),'g73')
lines[iG]=lines[iG]+r''' **R1553-A 已验**：$\deg R\in\{0\}\cup\{2n-5,2n-7,\dots\}$、$[t^{2n-5}]R\ge0$ 零反例（$n=5$ 全枚举 $766$ 加 $n=6,7$ 随机各 $120$）。'''
iL=find(lambda l:l.startswith('| R1551-E |'),'led')
lines.insert(iL+1,r'''| R1553-A | 第一阶初值统计：$\deg R\in\{0\}\cup\{2n-5,2n-7,\dots\}$（$n=5$ 全枚举 $766$：$\deg\in\{0,3,5\}$；$n=6,7$ 随机各 $120$：$\{0,5,7\}$、$\{0,5,7,9\}$）；$[t^{2n-5}]R\ge0$ 零反例（$n=5$ 全枚举、$n=6,7$ 随机） | COMPUTATIONALLY_VERIFIED｜r1553a_top1.py |''')
out='\n'.join(lines)
io.open(P,'w',encoding='utf-8',newline='').write(out)
print('backup',bak); print('lines',len(lines),'bytes',len(out.encode('utf-8')))
bad=[(i+1) for i,l in enumerate(lines) if l.count('$')%2]
print('unbalanced',bad[:4])
print('tabcr',[(i+1) for i,l in enumerate(lines) if chr(9) in l or chr(13) in l][:5])
