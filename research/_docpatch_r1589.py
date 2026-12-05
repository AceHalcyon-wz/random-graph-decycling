
# -*- coding: utf-8 -*-
import io, shutil, time
P='随机图去环数.md'
shutil.copy2(P,'logs/backups/随机图去环数.md_pre_r1589_%s.md'%time.strftime('%Y%m%d_%H%M%S'))
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
hit=[i for i,l in enumerate(L) if l.startswith('**R1580-B')]
assert len(hit)==1, hit
i=hit[0]
add=('（**R1589-A 残差类 $n=8$ 完整枚举**：同一度记账在 $n=8$ 上把参数完全定死——设 $e_{TT},e_{NT},e_{NN}$ 为终端-终端/终端-非终端/非终端-非终端边数，则 $e_{NN}=12-e_{NT}-e_{TT}$ 且 $e_{NT}+2e_{TT}\\le4$、$e_{NN}\\le\\binom{5}{2}=10$；脚本 research/r1589a_res8.py 按此穷尽枚举（终端度允许 $0$、允许重复外接）得残差类恰 **$2298$ 个图**（本质 $=$ 非终端侧 $K_5$ 或 $K_5$ 去 $1$–$2$ 边 $+\\le4$ 条外接边，非终端度全 $\\ge4$），逐图验证 **$2298/2298$ 满足形状 $u=-v$**，其中 $990$ 个 $S_{\\rm both}\\not\\equiv0$。结合 R1580-B 阶梯（非终端 $\\deg\\le3$ 一律可化归到更小图）与 R1588-A（$n\\le7$）$\\Longrightarrow$ **形状定理在 $n\\le8$ 全闭合**。）')
L[i]=L[i]+add
s='\n'.join(L)
io.open(P,'w',encoding='utf-8',newline='').write(s)
print('bytes',len(s.encode('utf-8')),'split',len(L))
print('odd-$',[k+1 for k,l in enumerate(L) if l.count('$')%2==1])
h=io.open('research/HANDOFF.md','r',encoding='utf-8').read()
old='**形状定理 $n\\le7$ 已闭合**'
if old in h:
    h=h.replace(old,'**形状定理 $n\\le7$ 已闭合**（R1589-A 进一步闭合到 $n\\le8$：$n=8$ 残差类穷尽枚举恰 2298 图，2298/2298 满足形状）')
    print('handoff patched')
else:
    print('pattern miss')
h=h.replace('瓶颈自 $n\\ge8$ 起','瓶颈自 $n\\ge9$ 起')
io.open('research/HANDOFF.md','w',encoding='utf-8',newline='').write(h)
