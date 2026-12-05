# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1867-A（$(BL)$ 的超加性形式与悬边核对；`PROVED`-恒等式）**：由「乘积式 polar $=$ 二次型 $Q$ 的交叉项和」，一行得
$$\Phi=Q\big(c(H)+c(H/g)\big)-Q\big(c(H)\big)-Q\big(c(H/g)\big),$$
故 $(BL)$ 等价于**超加性**
$$Q\big(c(H)+c(H/g)\big)\ \succeq\ Q\big(c(H)\big)+Q\big(c(H/g)\big),$$
即「$\Delta$-泛函在**收缩对**上超加」。两条推论：(i) 取重复自变量 $c(H/g)=c(H)$ 得 $\Phi=2Q(c(H))=2\Delta(H)$——这给出**悬边情形**（$H/g=H$）的精确值 $\Phi=2t\Delta(H)\succeq0$（与 R1844-A 的 $(1+t)^2$ 因子自洽：$(1+t)^2-1-t^2=2t$）；（ii）$(BL)$ 不是「逐项配对」而是一条**凸性/超加性**陈述，这与 R1864-A 的定量吸收读法互补：超加性说明两条「预算」（$Q(c)$ 与 $Q(c')$）之和足以支付交叉项，而 R1864-A 说明支付发生在双线性层。
**核对**：sympy 符号恒等式（$10$ 个独立符号）残差为 $0$；重复自变量情形的残差亦为 $0$。**注意**：本轮初稿曾把悬边情形误算为「$\Phi=2t\Delta(H)$ 需要数值核对」并写了一个索引错误的脚本（大写计数误取 $H+g$ 的计数），$30/40$「失败」全部来自该索引错误；改正后该情形是恒等式而非经验事实——记为一次**脚本索引**教训（与 R1817 的 multigraph 误读同类）。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1867.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1867 本轮差分**：%d 行 / %d B（相对 R1866 后基线 3195 行 / 687461 B）；增量 $=$ §9.8 的 R1867-A（$(BL)$ 的超加性形式 $+$ 悬边核对）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1867-A)** $(BL)\iff Q(c(H)+c(H/g))\succeq Q(c(H))+Q(c(H/g))$（**超加性**，`PROVED` 恒等式）；取 $c(H/g)=c(H)$ 得悬边情形 $\Phi=2\Delta(H)$（与 R1844-A 自洽）。""")
if 'R1867-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1867（$(BL)$ 超加性）**：sympy 恒等式 $\Phi=Q(c+c')-Q(c)-Q(c')$、悬边 $\Phi=2\Delta(H)$。"""
if 'R1867（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1867-A**：$(BL)\iff$ 超加性 $Q(c+c\')\succeq Q(c)+Q(c\')$（`PROVED`）；悬边 $\Phi=2\Delta(H)$。悬边核对脚本曾因大写计数误取 $H+g$ 而报 $30/40$「失败」，已改正并记为索引教训。\n')
if 'R1867-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
