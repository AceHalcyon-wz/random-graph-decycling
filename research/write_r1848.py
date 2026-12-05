# -*- coding: utf-8 -*-
"""Rewrite R1829-A with the corrected AM-GM condition (retract D-298) and add R1848-A."""
import io, os, shutil, time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md')
AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md')
BAK = os.path.join(ROOT, 'logs', 'backups')
os.makedirs(BAK, exist_ok=True)

s = io.open(DOC, encoding='utf-8').read()
i = s.find('**R1829-A')
k = s.find('\n\n**R', i + 5)
assert i > 0 and k > i
new = r'''**R1829-A（AM–GM 归约：正确充分条件为三事件不等式；D-298 撤回；`PROVED`-代数 $+$ 门）**：由 R1826-A，$\Delta=C_{uv}C_{vw}+ZC_{uw}-2ZC_{uvw}$。除以 $Z^2$，记 $p_\cdot=C_\cdot/Z$：
$$\frac{\Delta}{Z^2}=p_{uv}p_{vw}+p_{uw}-2p_{uvw}\ \ge\ 2\sqrt{p_{uv}p_{vw}\cdot p_{uw}}-2p_{uvw}=2\Big[\sqrt{p_{uv}p_{vw}p_{uw}}-p_{uvw}\Big],$$
（第二步为 AM–GM，两项均 $\ge0$）。故**充分条件**为
$$p_{uv}p_{vw}p_{uw}\ \ge\ p_{uvw}^2\qquad\big(\text{$C$ 形：}\ C_{uv}C_{vw}C_{uw}\ \ge\ Z\,C_{uvw}^2\big).$$
**勘误（D-298 撤回）**：原稿把 $\sqrt{Z^4p_{uv}p_{vw}p_{uw}}=Z^2\sqrt{p_{uv}p_{vw}p_{uw}}$ 误写为 $Z^{3/2}(\cdot)$，凭空多出一个 $Z$，于是检验了**错误强化** $p_{uv}p_{vw}p_{uw}\ge Zp_{uvw}^2$ 并据此立 D-298；正确条件不带 $Z$（$p$ 归一后自然消去）。**门**：$C_{uv}C_{vw}C_{uw}\ge ZC_{uvw}^2$ 在 $7500$ 组（$n\le7$、$m\le9$、$t\in\{1/2,1,2,3,5\}$）上**零违反**。**树族等号**：$r=t/(1+t)$ 下 $p_{uv}=r^{a}$、$p_{vw}=r^{b}$、$p_{uw}=r^{c}$、$p_{uvw}=r^{s}$（$s=(a+b+c)/2$），两边同等于 $r^{a+b+c}$。

**R1848-A（Kahn $k=2$ 的新充分目标：三事件不等式；`PROOF_CANDIDATE`）**：由 R1829-A，**$p_{uv}p_{vw}p_{uw}\ge p_{uvw}^2$ 对一切图与 $t>0$ $\Longrightarrow$ $\Delta\ge0$（点态）$\Longrightarrow$ Kahn $k=2$**。与 R1832-A/$(M1)$ 相比，该目标**无减号、无 $D-E$ 型差**，是纯乘法的「三事件负相依」；树族取等号说明它**不能靠丢余量证明**。**门**：$7500$（本轮）$+$ $9000$（R1829-A 原「独立事实」）合计 $16\,500$ 组**零反例**。**下轮**：以 $p_{uvw}\le\min(p_{uv},p_{vw},p_{uw})$ 与 $\min^3\le p_{uv}p_{vw}p_{uw}$ 之间的亏量为度量（$n=7$ 例极紧：$p_1p_2p_3=0.03396$ vs $p_{uvw}^2=0.03337$），求 $p_{uvw}^2/(p_1p_2p_3)$ 的极值图与取等结构。
'''
s = s[:i] + new + s[k:]
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1848.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1848 本轮差分**：$%d$ 行 / $%d$ B（相对 R1847 后基线 $3031$ 行 / $650\\,486$ B）；'
        '增量 $=$ §9.8 的 R1829-A 重写（D-298 撤回）$+$ R1848-A（三事件不等式为新充分目标）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i2 = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i2) == 1
k2 = i2[0]
add = (r"""**(R1848-A，`PROOF_CANDIDATE`)** Kahn $k=2$ 的新充分目标：**三事件不等式** $p_{uv}p_{vw}p_{uw}\ge p_{uvw}^2$（等价 $C_{uv}C_{vw}C_{uw}\ge ZC_{uvw}^2$），由 AM–GM 经 $\Delta/Z^2\ge2[\sqrt{p_1p_2p_3}-p_{uvw}]$ 推 $\Delta\ge0$；门 $16500$ 组零反例，树族取等号。**D-298 撤回**（原判据多乘一个 $Z$）。""")
if 'R1848-A' not in lines[k2]:
    lines[k2] = lines[k2].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = (r"""\n\n**R1848（三事件不等式）**：Kahn $k=2$ 的新充分目标 $p_{uv}p_{vw}p_{uw}\ge p_{uvw}^2$（AM–GM，门 $16500$ 零反例）；D-298 撤回。""")
if 'R1848（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)

d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1848-A（重写 R1829-A，D-298 撤回）**：AM–GM 的正确充分条件是**三事件不等式** $p_{uv}p_{vw}p_{uw}\\ge p_{uvw}^2$'
        '（$C$ 形 $C_{uv}C_{vw}C_{uw}\\ge ZC_{uvw}^2$），由 $\\Delta/Z^2\\ge2[\\sqrt{p_1p_2p_3}-p_{uvw}]$ 推 $\\Delta\\ge0$；'
        '门 $16500$ 组零反例、树族取等号。原 D-298 因把 $Z^2\\sqrt{p_1p_2p_3}$ 误写成 $Z^{3/2}(\\cdot)$ 而多乘一个 $Z$，**撤回**。\n')
if 'R1848-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)

print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'))
