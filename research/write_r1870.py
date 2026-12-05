# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1870-A（$(BL)$ 在「树 $+$ 弦」上的因式与零集；`COMPUTATIONAL`）**：$(M1)$ 的最小情形是 $H$ 为树、$g$ 为一弦（此时 $H+g$ 单圈、$H/g$ 双圈）。全枚举该族（$n\le6$，终端随机或固定）后 $\Phi$ 呈现**极刚性**的因式：
**（a）路 $P_n$，终端 $(0,1,2)$**：$n=5$：$\Phi(0,3)=t(1+t)^3$、$\Phi(0,4)=t^2(1+t)^2$、$\Phi(1,3)=\Phi(1,4)=\Phi(2,4)=0$；$n=6$：$\Phi(0,3)=t(1+t)^5$、$\Phi(0,4)=t^2(1+t)^4$、$\Phi(0,5)=t^3(1+t)^3$，其余五条弦全 $0$。
**（b）路 $P_6$，终端 $(0,1,5)$**（此时 $\Delta(T)=0$，因中位点处的臂 $\beta=0$）：
$$\Phi(0,2)=t^3(1+t)^3,\quad \Phi(0,3)=t^2(1+t)^2(1+2t)^2,\quad \Phi(0,4)=t(1+t)\big(1+3t+3t^2\big)^2,$$
其余五条弦全 $0$；注意 $1+2t=(1+t)^2-t^2=Z(C_2)$、$1+3t+3t^2=(1+t)^3-t^3=Z(C_3)$——即**平方因子恰是圈的森林多项式** $Z(C_{j+1})^2$，且 $\Phi=[t(1+t)]^{3-j}Z(C_{j+1})^2$（$j=0,1,2$ 对应远端点距 $2,3,4$）。
**（c）星 $K_{1,n-1}$，终端 $(0,1,2)$**：$\Phi(0,3)=t^2(1+t)^2(4t+3)$、$\Phi(1,3)=2t^2(1+t)^3$、$\Phi(3,4)=2t^2(1+t)^4(2t+1)$——**非平方形态**，故（b）的平方律是该族的特殊现象而非普适律。
**两条结论**：（i）**$(BL)$ 在树 $+$ 弦上大量取零**（路族里 $5/8$ 条弦 $\Phi\equiv0$，且不限于终端对边）——任何证明必须在这些例上**精确**，这解释了 D-305 的 $(BL2)$ 为何失败（零值例不允许把 $\mathrm{polar}(\delta,c')$ 单拆）；（ii）$\Phi$ 的最低次 $t^{\alpha}$ 与 $(1+t)$ 的最高次由 $\Delta(T)$ 的臂结构（R1846-A 的 $\alpha,\beta,\gamma$）与弦的位置共同决定，可作一般证明的「次数核对表」。
**门**：`r1870_tree_chord.py`（$P_5,P_6$、星 $K_{1,4},K_{1,5}$ 全弦枚举，因式已列）。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1870.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1870 本轮差分**：%d 行 / %d B（相对 R1869 后基线 3219 行 / 691853 B）；增量 $=$ §9.8 的 R1870-A（树 $+$ 弦上的因式与零集）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1870-A)** 树 $+$ 弦上 $\Phi$ 刚性因式：路族里 $5/8$ 条弦 $\Phi\equiv0$，$P_6$ 终端 $(0,1,5)$ 给 $\Phi=t^{3-j}(1+t)^{3-j}Z(C_{j+1})^2$；星族非平方。$(BL)$ 在该族上**大量取零**⟹ 证明必须精确。""")
if 'R1870-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1870（树 $+$ 弦的 $\Phi$）**：`r1870_tree_chord.py`（路/星全弦枚举与因式；零集）。"""
if 'R1870（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1870-A**：树 $+$ 弦上 $\Phi$ 的刚性因式（路族 $5/8$ 弦 $\Phi\equiv0$；$P_6$、终端 $(0,1,5)$ 给 $\Phi=[t(1+t)]^{3-j}Z(C_{j+1})^2$；星族非平方）⟹ $(BL)$ 在该族**大量取零**，证明须精确。\n')
if 'R1870-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
