# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1884-A（D-308：$K_4$ 因子不以「含过三终端的 $K_4$」为判据；`COMPUTATIONAL` no-go）**：R1883-A 观察到 $\Delta(K_4)/t=16t^3+19t^2+8t+1$ 出现在 $320/2380$ 例，自然猜测「$H$ 含一个经过全部三终端的 $K_4$ $\Rightarrow$ 该因子整除 $\Delta(H)$」。**答：假**。在 $2$-连通 $n=5$ 的 $2380$ 例上做交叉表（行 $=$ 是否含过三终端的 $K_4$，列 $=$ $16t^3+19t^2+8t+1$ 是否整除 $\Delta$）：
$$\text{含 }K_4\ \&\ \text{整除}:\ 40;\quad \text{含 }K_4\ \&\ \text{不整除}:\ \mathbf{160};\quad \text{不含}\ \&\ \text{整除}:\ 280;\quad \text{不含}\ \&\ \text{不整除}:\ 1900 .$$
即**两个方向都不成立**：含 $K_4$ 的 $200$ 例中 $160$ 例**不**整除（反例：$H=\{01,02,03,04,12,13,14,23\}$，终端 $(0,2,3)$ 或 $(1,2,3)$，$K_4$ 在 $\{0,1,2,3\}$ 上且含全部终端，但因子不整除）；不含过三终端 $K_4$ 的 $2180$ 例中 $280$ 例**却**整除。
**结论（D-308）**：$K_4$ 因子在 $\Delta$ 的因式中出现与否**不由「$H$ 是否含过三终端的 $K_4$」决定**；R1883-A 的「由 $K_4$ 型因子与单幂组装」只能当作**事实描述**，不能当作**结构判据**。要把它变成判据，须先找到一个真正决定该因子出现的**局部谓词**（候选：$u,v,w$ 是否两两相邻且共享一个公共邻点；本轮**未**验证该候选）。
**方法学（与 R1882-A 一致）**：「因子出现频率高」不是结构证据；本轮的交叉表是**必要条件检验**，故能给出干净的 no-go。
**门脚本**：$K_4$ 子图判定 $+$ 整除检验（交叉表如上）。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1884.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1884 本轮差分**：%d 行 / %d B（相对 R1883 后基线 3358 行 / 721619 B）；增量 $=$ §9.8 的 R1884-A（D-308：$K_4$ 因子的判据否证，交叉表 $40/160/280/1900$）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1884-A / D-308)** 「含过三终端的 $K_4$ $\Rightarrow$ $16t^3+19t^2+8t+1\mid\Delta$」**假**（交叉表 $40/160/280/1900$；反例 $H=\{01,02,03,04,12,13,14,23\}$、终端 $(0,2,3)$）。$K_4$ 因子只能作事实描述，不能作判据。""")
if 'R1884-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1884（D-308）**：$K_4$ 因子判据否证（交叉表 $40/160/280/1900$）。"""
if 'R1884（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1884-A / D-308**：「含过三终端的 $K_4$ $\Rightarrow$ $16t^3+19t^2+8t+1\mid\Delta$」**假**（交叉表 $40/160/280/1900$，反例 $H=\{01,02,03,04,12,13,14,23\}$、终端 $(0,2,3)$）；$K_4$ 因子只能作事实描述。\n')
if 'R1884-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
