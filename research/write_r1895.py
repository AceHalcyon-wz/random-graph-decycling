# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1895-A（承重链路的独立复核：$\mathrm{Cov}(e,f)=-t^2\Delta/Z^2$；`VERIFIED` $+$ 推论）**：R1894-A 的闭合只在 $\Delta$ 侧；本轮的要点是把它接到 Kahn $k=2$ 的那一步（R1220-A 的协方差恒等式）也**独立重算**一遍。做法：直接按森林测度算
$$Z=\sum_{F}t^{|F|},\quad P(e)=\frac1Z\sum_{F\ni e}t^{|F|},\quad P(e\wedge f)=\frac1Z\sum_{F\supseteq\{e,f\}}t^{|F|},\quad \mathrm{Cov}(e,f)=P(e\wedge f)-P(e)P(f),$$
其中 $e=(u,v)$、$f=(v,w)$ 共享顶点，与 R1894-A 同一批随机图（$n=5,6$、$m\le n+4$）；再与 $-\dfrac{t^2\Delta}{Z^2}$ 逐项比。**结果：$25/25$ 精确相等（符号 $t$ 上的恒等式，非数值）**。
**推论（穷举层）**：由 R1894-A（$n\le6$ 全部图 $\Delta\succeq_{\rm coeff}0$，$514\,278$ 例）与本轮的恒等式，
$$\boxed{\ \mathrm{Cov}(e,f)\le0\ \ \text{对一切}\ n\le6\ \text{的图、一切相邻边对与一切}\ t>0\ \text{成立（穷举），即系数级 Kahn } k=2\ \text{在该范围成立}\ }$$
**意义**：这是 $(L)$ 半边目前在**有限范围**内的最强断言（从「$\Delta\succeq0$」升级为「Kahn 不等式本身」），且两端（森林测度 vs 四量公式）都是独立重算的。
**局限**：$n\le6$ 的穷举**不构成**证明；$n\ge7$ 无覆盖；恒等式本身（R1220-A）在符号层已证，本轮只作证书复核。
**门脚本**：森林测度直接求和 $+$ 四量公式 $+$ $\mathrm{Cov}$ 比对（$25/25$）。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1895.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1895 本轮差分**：%d 行 / %d B（相对 R1894 后基线 3472 行 / 741807 B）；增量 $=$ §9.8 的 R1895-A（$\mathrm{Cov}=-t^2\Delta/Z^2$ 独立复核 $25/25$ $+$ 系数级 Kahn 在 $n\le6$ 的穷举推论）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1895-A)** 承重链路独立复核：按森林测度直接算 $\mathrm{Cov}(e,f)=P(e\wedge f)-P(e)P(f)$ 与 $-t^2\Delta/Z^2$ 在符号 $t$ 上**精确相等 $25/25$**；结合 R1894-A 得推论：$\mathrm{Cov}(e,f)\le0$ 对一切 $n\le6$ 的图、相邻边对与一切 $t>0$ 成立（即**系数级 Kahn $k=2$ 在 $n\le6$ 穷举成立**）。""")
if 'R1895-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1895（$\mathrm{Cov}$ 恒等式复核）**：森林测度 vs 四量公式，符号 $t$ 上 $25/25$；推论：系数级 Kahn $k=2$ 在 $n\le6$ 穷举成立。"""
if 'R1895（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1895-A**：承重链路独立复核 —— 森林测度直算 $\mathrm{Cov}(e,f)$ 与 $-t^2\Delta/Z^2$ 在符号 $t$ 上**精确相等 $25/25$**；故结合 R1894-A 得：$\mathrm{Cov}(e,f)\le0$ 对一切 $n\le6$ 的图、相邻边对与一切 $t>0$ 成立 ⟹ **系数级 Kahn $k=2$ 在 $n\le6$ 穷举成立**。\n')
if 'R1895-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
