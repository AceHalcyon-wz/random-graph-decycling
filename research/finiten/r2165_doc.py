# -*- coding: utf-8 -*-
"""Round: append R2165-A (DC leaf-edge closed form + shell census), update §0.0."""
import io, shutil

P = 'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
s = io.open(P, encoding='utf-8', newline='').read()
n0 = len(s.encode('utf-8')); l0 = s.count('\n')
shutil.copy2(P, 'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-02_pre_R2165.md')

ANCHOR6 = '\n## 6 严格下界机器\n'
assert s.count(ANCHOR6) == 1
R = r'''
R2165-A（DC 的叶边闭式与壳结构；PROVED 加计算）：(i) 若 $e=xy$、$x$ 为非终端叶（$\deg x=1$），则 $H-e\cong H/e\cong H-x$ 且终端标号不变，故 (DC) 退化为 $B(z,z)=Q(z(H-x))$，即 $T_{\rm c}(H-x)$，由 R2164-A 的归纳假设直接成立。故非终端叶边永远满足 (DC)，归纳义务只在 $\min\deg\ge2$ 的核上。(ii) 壳结构（COMPUTATIONALLY_VERIFIED）：(DC) 的 $t^0$ 系数恒 $0$（侧 $1$ 的森林必含 $e$，跨侧对最小次数为 $1$）；$40$ 个随机例（$n\le8$、含重边与断图）中 $24$ 例全部正次数系数严格 $>0$，$16$ 例的零系数只出现在最高两壳（例：$t^{11}$ 与 $t^{10}$ 为 $0$、$t^9$ 起为 $1$），无内部零、无负。故 (DC) 的紧性只在两端，顶壳义务与 $(BL)$ 的 $\tau^2\mathrm{TI}^2$ 结构同型，须按壳证。
门：叶边恒等式 $20/20$（$H-e$ 与 $H/e$ 同时等于 $H-x$ 的逐项核对）；壳普查 $40$ 例（记录零壳位置与最小正系数），脚本 `research/finiten/r2164_dccross.py` 复用加本轮内联。与旧结论关系：R2164-A 的归纳义务削去叶边一类；DC 的剩余定义域为 $2$-核/3-连通核，且底壳与顶壳各有一条显式义务。（Δ行 $+5$，ΔB $+2\,090$）

'''
s = s.replace(ANCHOR6, R + ANCHOR6, 1)

old = '最新 R = R2164-A。'
assert s.count(old) == 1
s = s.replace(old, '最新 R = R2165-A。', 1)

old2 = ('；④ 证 $T_{\\rm c}$ 的删—缩单靶 DC（$B(z(H-e),z(H/e))\\succeq0$，R2164-A；'
        '全图归纳的唯一前提，$(H_2)$ 同型）。')
assert s.count(old2) == 1
new2 = ('；④ 证 $T_{\\rm c}$ 的删—缩单靶 DC（R2164-A）：叶边已闭（R2165-A），'
        '剩余为 2-核/3-连通核的中间壳与顶壳。')
s = s.replace(old2, new2, 1)

assert '\r' not in s and '\t' not in s
io.open(P, 'w', encoding='utf-8', newline='\n').write(s)
n1 = len(s.encode('utf-8')); l1 = s.count('\n')
print('bytes %+d lines %+d pipes %d dollars_even %s' % (n1 - n0, l1 - l0, s.count('|'), s.count('$') % 2 == 0))
