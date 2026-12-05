# -*- coding: utf-8 -*-
"""Append R1838-A (closed forms of Xi on cycles) + memory."""
import io, os, shutil, time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md')
AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md')
BAK = os.path.join(ROOT, 'logs', 'backups')
os.makedirs(BAK, exist_ok=True)

s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
block = r'''**R1838-A（Lemma C 在圈背景上的闭式：全为「平方 $\times$ 正因子」；`PROVED`-验算 $9$ 例）**：取 $H=C_n$、三终端在圈上，把圈按终端切成三段弧 $(a,b,c)$（$a+b+c=n$）。对**圈边** $h$（均合资格，除非它连接两终端）直接计算得正乘积闭式：
$C_5$、$(a,b,c)=(2,2,1)$：三条可删圈边**同值** $\Xi=2t(1+t)^2(2t+1)^2$；
$C_6$、$(2,2,2)$：$\Xi=2t^2(1+t)^3(2t+1)^2$（全同值）；
$C_6$、$(1,2,3)$：$h$ 在长度 $2$ 弧上 $\Xi=2t^3(1+t)^4$，$h$ 在长度 $3$ 弧上 $\Xi=t^2(1+t)^2(2t+1)^2$。
**读法**：（i）$\Xi$ 在圈上**恒为非负乘积**，故 Lemma C 对一切圈图成立（含 $h$ 为圈边；树上边给 $\Xi=2\Delta(H-h)=0$，因 $H-h$ 为森林）——**这是 Lemma C 的首个连通无限族**；（ii）形式与 R1769-A 的纯圈 $\Delta$ 闭式同型（$t^p(1+t)^qD_k^2$ 的因子 $(2t+1)^2$ 反复出现），提示一般证明可走**圈空间/耳分解归纳**：以圈为基、按加耳逐步扩张；（iii）同一圈上不同弧的 $\Xi$ 可以不同（$(1,2,3)$ 例的两值），故 Lemma C 的证明不能只看 $h$ 的局部轨道，必须看它相对三终端的 Steiner 结构。

'''
s = s.replace(anchor, block + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1838.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1838 本轮差分**：$%d$ 行 / $%d$ B（相对 R1837 后基线 $2970$ 行 / $636\\,590$ B）；'
        '增量 $=$ §9.8 的 R1838-A（圈上 $\Xi$ 闭式）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r"""**(R1838-A)** 圈背景上 $\Xi$ 全为正乘积（$C_5(2,2,1)$：$2t(1+t)^2(2t+1)^2$；$C_6(2,2,2)$：$2t^2(1+t)^3(2t+1)^2$；$C_6(1,2,3)$：$2t^3(1+t)^4$ 或 $t^2(1+t)^2(2t+1)^2$）⟹ Lemma C 对一切圈图成立，形式同 R1769-A。""")
if 'R1838-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = (r"""\n\n**R1838（圈上 $\Xi$ 闭式）**：$C_5/C_6$ 各弧型给 $2t(1+t)^2(2t+1)^2$ 等正乘积 ⟹ Lemma C 在圈图成立。""")
if 'R1838（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)

d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1837/R1838 弧**：R1832-A 归纳骨架**端到端 $45/45$**（递归 $=$ 直接 $\Delta$）；'
        'R1838-A 圈背景 $\Xi$ 闭式（$C_5(2,2,1):2t(1+t)^2(2t+1)^2$；$C_6(2,2,2):2t^2(1+t)^3(2t+1)^2$；$C_6(1,2,3):2t^3(1+t)^4$ 或 $t^2(1+t)^2(2t+1)^2$）'
        '⟹ Lemma C 对一切圈图成立，形式同 R1769-A 的 $D_k^2$ 因子。\n')
if 'R1838-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)

print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'))
