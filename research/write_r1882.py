# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1882-A（$\Phi$ 的三层粗化测量；`COMPUTATIONAL`，为 R1881-R 的甲路径取证）**：在 R1880-A 的 $518$ 个 $2$-连通 $n=5$ 例上，把三层等价关系并列统计：
$$\text{带框同构类}\ 506\quad\longrightarrow\quad (c(H),c(H/g))\ \text{的对}\ 254\quad\longrightarrow\quad \Phi\ \text{的值}\ 59 .$$
（"带框" $=$ 图 $+$ 有序终端三元组 $+$ 弦；同构判定用 $5!=120$ 个置换取字典序最小代表元。）三项事实：**(i)** $\Phi$ 在每个带框同构类上**常值**（$506$ 类各只有 $1$ 个值，必然，因 $\Phi$ 是同构不变量）；**(ii)** 每个 $(c,c')$ 对也只给 $1$ 个 $\Phi$（因 $\Phi$ 是这十个多项式的显函数）；**(iii)** $59$ 个 $\Phi$ 值中有多个对应到**不同**的 $(c,c')$ 对，最多 **$15$ 个**对共享同一个 $\Phi$——故 $\Phi$ 在计数对上**非单射**。
**解释与限度（重要）**：第一层塌缩 $506\to254$ **完全**由「$\Phi$ 只依赖十个计数」解释，**不构成**任何局部性证据；第二层塌缩 $254\to59$ 说明 $\Phi$ 是十个计数的一个**有丢失**的函数（$2Q$ 型的二次函数本应有丢失，并不意外）。因此**本测量不能用来支持** R1881-R 的甲路径——甲需要的是**结构性**刻画（哪些图的 $\Phi$ 相同、为什么），而不是计数上的塌缩比。**记录为方法论注记**：以「不同值个数」为证据的局部性论证是**弱证据**，须以「同 $\Phi$ 的两族图之间的显式变换」取代。
**门脚本**：同 R1880-A（$+$ 同构类判定与 $(c,c')$ 分桶）。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1882.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1882 本轮差分**：%d 行 / %d B（相对 R1881 后基线 3340 行 / 717539 B）；增量 $=$ §9.8 的 R1882-A（$\Phi$ 三层粗化测量 $506/254/59$ $+$ 方法论注记：计数塌缩不是局部性证据）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1882-A)** $\Phi$ 三层粗化：带框同构类 $506$ $\to$ $(c,c')$ 对 $254$ $\to$ $\Phi$ 值 $59$；$\Phi$ 在计数对上**非单射**（最多 $15$ 对共享一值）。**方法论**：计数塌缩**不是**局部性证据，甲路径须给显式变换。""")
if 'R1882-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1882（$\Phi$ 三层粗化）**：$506\to254\to59$；计数塌缩不构成局部性证据。"""
if 'R1882（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1882-A**：$\Phi$ 三层粗化 $506$（带框同构类）$\to254$（$(c,c\')$ 对）$\to59$（$\Phi$ 值）；$\Phi$ 在计数对上非单射（最多 $15$ 对共享一值）。**方法论注记**：计数塌缩**不是**局部性证据，R1881-R 甲路径须给「同 $\Phi$ 两族图之间的显式变换」。\n')
if 'R1882-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
