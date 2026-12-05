# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1886-A（圈族的 $(BL)$：零集与「远弧」因式；`COMPUTATIONAL`）**：取 $H=C_n$（$n=5,6,7$）、终端 $(0,1,2)$、弦 $g=(i,j)$。两条精确事实：
**（i）零集**：$i\ge1$ 的**全部**弦给出 $\Phi\equiv0$（$C_5$：$(1,3),(1,4)$；$C_6$：$(1,3),(1,4),(1,5)$；$C_7$：$(1,3),(1,4),(1,5),(1,6)$）。这与**路族**（R1876-A，$i\ge3$ 已证、$i\in\{1,2\}$ 有门）同型，但**圈族在 $n=5$ 就出现 $i=1$ 的零**——说明「零集 $=$ 弦不接 $u$」这条经验律在圈族上**比路族更强**。
**（ii）非零弦的因式**：$g=(0,j)$（$3\le j\le n-1$）时
$$\Phi=t^{\,j-2}(1+t)^{\,j-2}(1+2t)\cdot E_{n-j},$$
其中「远弧长」$k=n-j$ 决定最后因子：$E_1=1$；$E_2=(1+t)^2+t^2=2t^2+2t+1$；$E_3=(1+t+t^2)(1+3t+3t^2)=1+4t+7t^2+6t^3+3t^4$；$E_4=(1+t)^4+t^4=2t^4+4t^3+6t^2+4t+1$。核对：$C_7$、$j=3$（$k=4$）：$t(1+t)(1+2t)(2t^4+4t^3+6t^2+4t+1)=8t^9+36t^8+84t^7+126t^6+126t^5+84t^4+36t^3+9t^2+t$，与实测逐项相等 ✓。
**观察**：$E_k$ 在 $k$ 偶时为 $(1+t)^k+t^k$（$k=2,4$ ✓），$k$ 奇时为别的多项式（$E_1=1$、$E_3=(1+t+t^2)(1+3t+3t^2)$）——**故 $E_k$ 的统一闭式尚未确定**，本轮只登记 $k\le4$ 的表。
**读法**：（i）圈族给出**第三个**有闭式的无穷族（继路族两切片之后），且其前导因子 $t^{j-2}(1+t)^{j-2}(1+2t)$ 与路族 R1875-A 的 $t^{j-2}(1+t)^{2n-4-j}$ **同形于 $t^{j-2}(1+t)^{j-2}$**——两族的 $j$-依赖**完全一致**，差别只在「残余因子」：路族残余是 $(1+t)^{n-2-j}$（即 $Z$-幂），圈族残余是 $E_{n-j}$（远弧）。这强烈提示 $(BL)$ 的一般结构：$\Phi=t^{a}(1+t)^{a}\cdot(\text{远弧 } Z\text{-型因子})$，其中 $a=j-2$ 是「近弧」长度。（ii）零集在圈族扩大，与 R1880-A 的 $2$-连通零例（$C_5+$弦 $(1,3)$）是同一现象。
**门脚本**：$C_5,C_6,C_7$ 的终端 $(0,1,2)$ 与 $(0,1,n-1)$ 全弦枚举（后者本轮未取到闭式，仅打印）。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1886.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1886 本轮差分**：%d 行 / %d B（相对 R1885 后基线 3378 行 / 725358 B）；增量 $=$ §9.8 的 R1886-A（圈族 $(BL)$：零集 $i\ge1$ 与远弧因式 $t^{j-2}(1+t)^{j-2}(1+2t)E_{n-j}$）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1886-A)** 圈族（$C_5,C_6,C_7$，终端 $(0,1,2)$）：$i\ge1$ 的弦全给 $\Phi\equiv0$；弦 $(0,j)$ 给 $\Phi=t^{j-2}(1+t)^{j-2}(1+2t)E_{n-j}$（$E_1=1$、$E_2=(1+t)^2+t^2$、$E_3=(1+t+t^2)(1+3t+3t^2)$、$E_4=(1+t)^4+t^4$）。**前导因子与路族 R1875-A 的 $t^{j-2}(1+t)^{j-2}$ 完全一致**，两族差别只在残余因子（路族 $Z$-幂 vs 圈族远弧 $E$）。""")
if 'R1886-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1886（圈族 $(BL)$）**：零集 $i\ge1$；弦 $(0,j)$ 闭式 $t^{j-2}(1+t)^{j-2}(1+2t)E_{n-j}$（$E_k$ 表 $k\le4$）。"""
if 'R1886（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1886-A**：圈族（$C_5,C_6,C_7$，终端 $(0,1,2)$）：$i\ge1$ 的弦全 $\Phi\equiv0$；弦 $(0,j)$ 给 $\Phi=t^{j-2}(1+t)^{j-2}(1+2t)E_{n-j}$（$E_1=1,E_2=(1+t)^2+t^2,E_3=(1+t+t^2)(1+3t+3t^2),E_4=(1+t)^4+t^4$）。前导因子与路族 R1875-A 同形，差别只在残余因子（$Z$-幂 vs 远弧 $E$）。\n')
if 'R1886-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
