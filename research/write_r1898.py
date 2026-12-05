# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1898-A（$n=7$ 稀疏档的平方结构：50/50 含平方因子，但全平方形态仅 12/60；`COMPUTATIONAL`）**：执行 R1897-A 队首的下一动作 ①：$2$-连通 $n=7$、$m\in\{8,9,10\}$、终端 $(0,1,2)$ 抽样 $60$ 例，两条测量：
$$\text{含至少一个平方因子}:\ \mathbf{60/60};\qquad \text{整体呈}\ t^a(1+t)^b\cdot\square\ (\text{或 }0):\ \mathbf{12/60}.$$
**两条结论**：（i）「含平方因子」这一性质**从 $n=6$ 延续到 $n=7$**（$60/60$），支持「$\Delta$ 的因子中总有一部分是平方」的结构直觉；（ii）但**整体平方形态在 $n=7$ 已崩**（仅 $12/60$），与 R1845-A/D-302 在单圈层观察到的「非平方」一致，并把它推到 $2$-连通 $n=7$ 层——故**统一恒等式不能取「单一平方」形式**，只能取**平方和**（或多个平方项之组合）。这直接限定 R1897-A 主靶的形状：靶应为 $\Delta=\sum_i t^{a_i}(1+t)^{b_i}P_i^2$（$P_i$ 为某些「局部圈/臂」多项式），而非 $\Delta=t^a(1+t)^bP^2$。
**样本形态**：全平方例如 $t^2(1+t)^2(1+2t)^2(6t^2+4t+1)^2$、$t(1+t)(21t^4+32t^3+21t^2+7t+1)^2$；非全平方例如 $t(1+2t)(5t^2+4t+1)^2(50t^4+59t^3+\cdots)$（括号内 $4$ 次式非平方）、$t^2(2809t^8+\cdots)$（$8$ 次式非平方）。
**门脚本**：抽样 $60$ 例（$2$-连通判定 $+$ 五型枚举 $+$ `factor_list` 的指数奇偶判定）。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1898.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1898 本轮差分**：%d 行 / %d B（相对 R1897 后基线 3503 行 / 748188 B）；增量 $=$ §9.8 的 R1898-A（$n=7$ 稀疏档：含平方因子 $60/60$、全平方形态 $12/60$ $\Rightarrow$ 主靶改为平方和形式）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1898-A)** $n=7$ 稀疏档（$2$-连通、$m=8..10$、$60$ 例）：含平方因子 **$60/60$**、整体 $t^a(1+t)^b\square$ 形态仅 **$12/60$** ⟹ 统一恒等式**不能取单一平方**，靶应为平方和 $\Delta=\sum_i t^{a_i}(1+t)^{b_i}P_i^2$。""")
if 'R1898-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1898（$n=7$ 平方结构）**：含平方 $60/60$、全平方 $12/60$ ⟹ 主靶改平方和。"""
if 'R1898（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1898-A**：$n=7$ 稀疏档（$2$-连通 $m=8..10$、$60$ 例）：含平方因子 $60/60$、但整体 $t^a(1+t)^b\square$ 仅 $12/60$ ⟹ 统一恒等式不能取单一平方，靶改为**平方和** $\Delta=\sum_i t^{a_i}(1+t)^{b_i}P_i^2$。\n')
if 'R1898-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)), 'dollars', s.count('$$'))
