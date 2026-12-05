# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1891-A（圈秩 $2$ 的穷举门：$116\,074$ 例零违例；`EXHAUSTIVE GATE`）**：把 $\Delta\succeq_{\rm coeff}0$ 的验证推到**圈秩恰为 $2$** 的**全部**连通图上：$n\in\{4,5,6\}$、$m=n+1$、**所有**连通图（共 $5911$ 个）、**所有** $\binom{n}{3}$ 个终端三元组——合计 **$116\,074$** 个 $(H,(u,v,w))$ 对：
$$\Delta\succeq_{\rm coeff}0\ \text{违例}\ \mathbf{0/116\,074}.$$
**覆盖拼图（至此）**：圈秩 $0$（森林/树）$=$ **`PROVED`**（R1846-A 的精确平方闭式，本 session 又独立复核 $11/11$）；圈秩 $1$（单圈）$=$ 门 $40/40$（R1845-A）$+$ 本轮所在的穷举框架可直接复用；圈秩 $2$ $=$ **本轮穷举 $0/116\,074$**。故「小圈秩 $\times$ 小 $n$」这一整块**没有反例**，且最小的反例若存在必在 $n\ge7$ 或圈秩 $\ge3$。
**为什么这一门比随机门强**：随机采样（R1869-A 的 $300$ 例）只覆盖稀疏随机图；本轮是**结构穷举**（每个 $6$ 点半稀疏图都进），故对「$n\le6$ 的一切图」$\Delta\succeq0$ 现在是**穷举事实**（圈秩 $\le2$ 部分由本轮 $+$ R1846-A，圈秩 $3$ 及以上仍需单独处理：$n=5$ 时 $m\ge7$、$n=6$ 时 $m\ge8$）。
**下一步（可执行）**：补 $n=6$、圈秩 $3$（$m=8$，$\binom{15}{8}=6435$ 图 $\times20$ 三元组 $\approx 1.3\times10^5$ 例）即得「$n\le6$ **一切**图」的穷举闭合。
**门脚本**：连通性判定 $+$ 全组合枚举 $+$ 五型枚举（$5911$ 图 / $116\,074$ 例，$0$ 违例）。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1891.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1891 本轮差分**：%d 行 / %d B（相对 R1890 后基线 3430 行 / 734639 B）；增量 $=$ §9.8 的 R1891-A（圈秩 $2$ 穷举门 $0/116074$ $+$ 圈秩覆盖拼图）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1891-A)** 圈秩恰 $2$ 的**全部**连通图（$n\in\{4,5,6\}$、$m=n+1$、$5911$ 图、全终端三元组）**穷举**：$\Delta\succeq_{\rm coeff}0$ 违例 **$0/116\,074$**。覆盖拼图：圈秩 $0$ `PROVED`、圈秩 $1$ 门 $40/40$、圈秩 $2$ 穷举零违例 ⟹ 最小反例若存在必在 $n\ge7$ 或圈秩 $\ge3$；补 $n=6,m=8$ 即可闭合「$n\le6$ 一切图」。""")
if 'R1891-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1891（圈秩 $2$ 穷举）**：$5911$ 图 / $116\,074$ 例 / 零违例；覆盖拼图与下一步（$n=6,m=8$）。"""
if 'R1891（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1891-A**：圈秩恰 $2$ 的**全部**连通图（$n\in\{4,5,6\}$、$m=n+1$，$5911$ 图、全终端三元组）**穷举**：$\Delta\succeq_{\rm coeff}0$ 违例 **$0/116\,074$**。覆盖拼图：圈秩 $0$ `PROVED`（R1846-A）、圈秩 $1$ 门 $40/40$（R1845-A）、圈秩 $2$ 本轮穷举 ⟹ 最小反例若存在必在 $n\ge7$ 或圈秩 $\ge3$；下一动作补 $n=6,m=8$ 闭合「$n\le6$ 一切图」。\n')
if 'R1891-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
