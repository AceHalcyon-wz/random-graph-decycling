# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1890-A（$\Delta$ 形态数的增长：乙路径「有限张表」判死；`COMPUTATIONAL` $+$ 一条正面规律）**：R1883-A 在 $2$-连通 $n=5$ 上得 $\Delta$ 的 $31$ 种因式（$2380$ 例，比值 $0.013$）。本轮把同一测量推到 $n=6$（随机 $2$-连通、$m\in[7,10]$、终端 $(0,1,2)$、$220$ 例，拒采样）：
$$\text{不同因式}\ \mathbf{146}\ \text{种};\qquad \text{比值}\ 146/220=\mathbf{0.66}\quad(\text{对照 } n=5:\ 31/2380=0.013).$$
**判决（D-310）**：比值从 $0.013$ 跳到 $0.66$，即从 $n=6$ 起 $\Delta$ 的因式**几乎与图一一对应**——「$2$-连通的 $\Delta$ 可封口为有限张表」的乙路径变体**判死**。$\Phi$ 侧（$59$ 种 / $518$ 例）与 $\Delta$ 侧（$146$ 种 / $220$ 例）**同时**死于形态爆炸，故「按因式分类」这一族思路（甲、乙的表格化版本）全部出局。
**正面规律（本轮唯一）**：$146/146$ 个因式**全部含至少一个平方因子**（sympy `factor` 输出中 `**2` 及以上出现）；例如
$$2t^2(2t+1)^2(3t+1)^2(2t^2+2t+1);\qquad 2t^2(2t+1)^4(2t^2+2t+1);\qquad 2t^2(20t^2+8t+1)(40t^4+51t^3+28t^2+8t+1).$$
注意这只是「含某个平方因子」，**弱于** D-302 判死的「$t^p(1+t)^qS^2$ 全平方形态」；两者不矛盾。
**下一步（唯一剩下的结构方向）**：既然因式不可枚举，就应回到**代数恒等式**——即找一个把 $\Delta$ 写成「显号平方和」的**统一恒等式**（如 R1857-A 的 Schur 余机制在 $2$-连通层的一般化），而不是分类。这与 R1881-R 的甲路径（不变量）也不同：不变量路线已由 D-309 判死。
**门脚本**：拒采样 $220$ 例（$2$-连通判定 $+$ 五型枚举 $+$ `factor`），比值与平方计数如上。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1890.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1890 本轮差分**：%d 行 / %d B（相对 R1889 后基线 3419 行 / 732604 B）；增量 $=$ §9.8 的 R1890-A（$\Delta$ 形态爆炸 $146/220$ 比值 $0.66$ 判死「有限张表」$+$ $146/146$ 含平方因子的正面规律）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1890-A / D-310)** $\Delta$ 因式数在 $2$-连通 $n=6$（$220$ 例采样）达 **$146$** 种、比值 $0.66$（$n=5$ 为 $31/2380=0.013$）⟹ 「因式分类/有限张表」（甲、乙的表格版）**全部判死**；唯一正面规律：$146/146$ 含平方因子（弱于 D-302 判死的全平方形态）。**剩余方向 $=$ 找统一代数恒等式（Schur 余机制在 $2$-连通层的推广）**。""")
if 'R1890-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1890（$\Delta$ 形态爆炸）**：$n=6$ 采样 $220$ 例、$146$ 种因式（$0.66$）；$146/146$ 含平方因子；有限张表判死。"""
if 'R1890（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1890-A / D-310**：$\Delta$ 因式数在 $2$-连通 $n=6$（$220$ 例采样）达 $146$ 种、比值 $0.66$（$n=5$：$31/2380=0.013$）⟹ 「因式分类/有限张表」（甲、乙的表格版）**全部判死**；唯一正面规律 $146/146$ 含平方因子（弱于 D-302）。剩余方向 $=$ 统一代数恒等式（Schur 余机制推广）。\n')
if 'R1890-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
