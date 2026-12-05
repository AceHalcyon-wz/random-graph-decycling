# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1878-A（$n=5$ 穷举普查；`COMPUTATIONAL`，穷举门）**：$n=5$ 的**全部** $1024$ 个图、终端 $(0,1,2)$、全部非终端对的非边 $g$（弦）共 **$3584$** 个 $(H,g)$ 对：
$$\Phi\succeq_{\rm coeff}0\ \text{违例}\ \mathbf{0/3584};\qquad \Phi\equiv0:\ 816\ (22.8\%);\qquad \Phi>0:\ 2768 .$$
**最小正值** $2t^2+8t^3+12t^4+10t^5$ 由**至少四个不同**的 $H$ 取到（例如 $H=\{01,03,04,12,13,23,24\}$、$g=(1,4)$；$H=\{01,03,04,12,14,23,24\}$、$g=(1,3)$ 等）——**同一 $\Phi$ 出现在不同 $H$ 上**，这是「$\Phi$ 只依赖局部核」的第一条证据（R1879-A 给出精确形式）。
**局限**：只覆盖 $n=5$ 与固定终端；$22.8\%$ 的零率说明 $(BL)$ 在该尺度上**大量取等**，与 R1870-A/R1875-A 一致。

''' + r'''**R1879-A（$\Phi$ 在割点上的乘性：$(BL)$ 归约到 2-连通核；`PROVED` $+$ 门）**：设 $H=H_1\cup H_2$、$H_1\cap H_2=\{x\}$ 为单个顶点，终端 $\{u,v,w\}\subseteq H_1$、弦 $g\subseteq E(H_1)$。则
$$\Phi(H,g)=\Phi(H_1,g)\cdot Z(H_2)^{2}.$$
**证明**：由 R1839-A 的块因子化，$H$ 的五型计数逐型等于 $H_1$ 的对应计数乘 $Z(H_2)$（$x$ 是割点、$H_2$ 不含终端），$H/g$ 同理（$g\subseteq H_1$ 故 $x$ 在 $H/g$ 中仍是割点、$H_2$ 不变）；而 $\Phi$ 对 $(c(H),c(H/g))$ 是**双线性**的（R1867-A：$\Phi=Q(c+c')-Q(c)-Q(c')$ 的两交叉项），故每个因子各出一个 $Z(H_2)$，合计 $Z(H_2)^2$。$\square$
**门（$6/6$，精确因式）**：取 $n=7$、终端 $(0,1,2)$、$g=(0,3)$、核 $=K_4$ 于 $\{0,1,2,3\}$，六种不同的「尾」（均只在顶点 $3$ 与核相接，故 $3$ 是割点）：
$$\text{三边星/三边路}:\ \Phi=t(1+t)^6(16t^2+13t+3);\qquad \text{两边星/两边路}:\ \Phi=t(1+t)^4(16t^2+13t+3);$$
$$\text{三角尾}:\ \Phi=t\,Z(C_3)^2(16t^2+13t+3);\qquad \text{四圈尾}:\ \Phi=t\,Z(C_4)^2(16t^2+13t+3),$$
其中 $Z(C_3)=3t^2+3t+1$、$Z(C_4)=(1+2t)(2t^2+2t+1)$——**核因子 $16t^2+13t+3$ 在六例中逐字不变**，尾部只贡献 $Z(\text{尾})^2$，与引理完全一致。
**两条结论**：（i）$(BL)$ **归约到 2-连通（无割点）的 $H$**（与 $\Delta$ 的 R1839-A 归约同构），且路径族之所以「可算」，正是因为它按割点分解后核极小；（ii）**核的第一例**：$K_4$ 去掉弦 $g$、终端 $(0,1,2)$ 时
$$\Phi_{\rm core}=t\,(16t^2+13t+3)=3t+13t^2+16t^3 ,$$
即 2-连通层的第一个显式值（$3$ 即 $K_4$ 中「三终端分离」的极大秩数）。**下一步**：枚举 $n\le6$ 的**全部 2-连通核**并逐个给出 $\Phi$ 的闭式，即把 $(BL)$ 化为有限个 2-连通基例的表格。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1879.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1878$-$R1879 本轮差分**：%d 行 / %d B（相对 R1877 后基线 3302 行 / 708895 B）；增量 $=$ §9.8 的 R1878-A（$n=5$ 穷举普查 $3584$ 例）$+$ R1879-A（$\Phi$ 的割点乘性 `PROVED`、归约到 2-连通核、核的首个显式值）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1878-A)** $n=5$ **穷举**普查 $3584$ 个 $(H,g)$：$\Phi\succeq0$ 违例 $0/3584$；零 $816$（$22.8\%$）；最小正值 $2t^2+8t^3+12t^4+10t^5$ 由 $4$ 个不同 $H$ 取到（局部核迹象）。"""
       r"""**(R1879-A)** $\Phi$ **割点乘性** `PROVED`：$H=H_1\cup H_2$、割点 $x$、终端与 $g$ 在 $H_1$ 内 $\Rightarrow\Phi(H,g)=\Phi(H_1,g)Z(H_2)^2$（门 $6/6$，核因子 $16t^2+13t+3$ 逐字不变）⟹ $(BL)$ 归约到 **2-连通核**；核首例 $\Phi(K_4-g)=t(16t^2+13t+3)$。""")
if 'R1879-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = (r"""\n**R1878（$n=5$ 穷举）**：`r1878_census5.py`（$3584$ 例零违例、$816$ 零、$2768$ 正）。"""
       r"""\n**R1879（$\Phi$ 割点乘性）**：核 $+$ 六种尾的精确因式；归约到 2-连通核；$\Phi(K_4-g)=t(16t^2+13t+3)$。""")
if 'R1879（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1878-A**：$n=5$ 穷举普查 $3584$ 例，$\Phi\succeq0$ 违例 $0$；零 $816$（$22.8\%$）、正 $2768$；最小正值 $2t^2+8t^3+12t^4+10t^5$ 由 $4$ 个不同 $H$ 取到。\n'
        '- **R1879-A**：$\Phi$ **割点乘性** `PROVED`：$\Phi(H,g)=\Phi(H_1,g)Z(H_2)^2$（双线性 $+$ R1839-A），门 $6/6$（核因子 $16t^2+13t+3$ 不变；三角尾给 $Z(C_3)^2$、四圈尾给 $Z(C_4)^2$）⟹ $(BL)$ 归约到 **2-连通核**；核首例 $\Phi(K_4-g)=t(16t^2+13t+3)$。\n')
if 'R1879-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
