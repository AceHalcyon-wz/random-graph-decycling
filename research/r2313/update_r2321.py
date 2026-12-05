# -*- coding: utf-8 -*-
"""R2321-A: retract R2320-A values (wrong class set on A side), give corrected values."""
import io, os, shutil, time, sympy as sp

P = r'D:\Users\15272\Desktop\AI4MATH\随机图去环数.md'
B = r'D:\Users\15272\Desktop\AI4MATH\logs\backups\decycling_before_r2321_' + time.strftime('%Y%m%d_%H%M%S') + '.md'
shutil.copy2(P, B)
s = io.open(P, 'r', encoding='utf-8', newline='').read()
old_lines = s.count('\n'); old_len = len(s.encode('utf-8'))

# corrected values (from full_poly_probe.py, cross-checked with K5 closed form)
vals = [('K4',19),('K5',419),('K6',58320),('Q3',19576),('W5',2326),('W4',235),('C5',3),('K33',1458),('Petersen',607200)]
fac = ', '.join('%s:%s'%(n,sp.factorint(v)) for n,v in vals)
sq = [n for n,v in vals if sp.integer_nthroot(v,2)[1]]
div = [(n, v//c) for (n,v),c in zip(vals,[4,25,216,80,33,12,1,27,400]) if v % c == 0]
print('factors', fac); print('squares', sq); print('div', div)

block = r'''**R2321-A（R2320-A 数值撤回与修正后的次顶层判读；COMPUTATIONALLY_VERIFIED 加勘误）**：探针头：$\mathcal G=T_{\rm c}$ 的次顶层壳，对象 = 修正后的 $T_{2n-5}$，量词 = 九个具名图，定义域 = 所列图，状态 `COMPUTATIONALLY_VERIFIED`；$\mathcal P_1$ = 撤回错误值并给出正确值；$\mathcal P_2$ = 两种最简形态在正确值下的判定。
**R2321-A(i)（撤回；精确）**：R2320-A(i) 的 $A$ 侧类集合误记为 $\{a,b,c\}$，而 R2311-A(i) 定义 $A=\{n,b,c\}$（$B=\{n,a,c\}$ 无误）；故 $A_2=Z_A(n-2)$ 与 $A_3=Z_A(n-3)$ 各多计一个 $a$ 类，`second_top_probe.py` 的九图值（$47,2\,050,\dots$）及其因子分解全部作废。修正引擎 `full_poly_probe.py` 用全多项式卷积 $T=A\,B-nZ$，其 $K_5$ 输出 $[0,1,17,119,419,775,625]$ 与 R1765-B 的闭式 $t(625t^5+775t^4+419t^3+119t^2+17t+1)$ 逐位一致。
**R2321-A(ii)（正确值；精确）**：$K_4:19$；$K_5:419$（素数）；$K_6:58\,320=2^4\cdot3^6\cdot5$；$Q_3:19\,576=2^3\cdot2447$（$2447$ 素数）；$W_5:2\,326=2\cdot1163$（1163 素数）；$W_4:235=5\cdot47$；$C_5:3$；$K_{3,3}:1\,458=2\cdot3^6$；Petersen：$607\,200=2^5\cdot3\cdot5^2\cdot11\cdot23$。顶层仍为 $T_{2n-4}=c^2$（九图分别为 $16,625,46\,656,6\,400,1\,089,144,1,729,160\,000$）。
**R2321-A(iii)（修正后的判定）**：九个次顶层值无一为完全平方；$c_{n-2}\mid T_{2n-5}$ 只在 $K_6$（$270$）、$K_{3,3}$（$54$）、Petersen（$1\,518$）与 $C_5$（$c=1$ 平凡）成立，在 $K_4,K_5,Q_3,W_5,W_4$ 失败（$4/9$）。R2320-A(ii) 的定性结论（顶层平方结构不向次顶层自然延伸，两种最简形态判否）在正确值下仍成立，但其数值与因子分解须以本条为准。
**R2321-A(iv)（教训与门）**：类集合 $A=\{n,b,c\}$、$B=\{n,a,c\}$ 的任何计算式必须先断言端点类名；本条错误属实现层（引擎读错集合），非数学反例。门：`research/r2313/full_poly_probe.py`（九图全多项式）与 `topshell_exact.py`（顶层独立路径）。
(Δ行 +5, ΔB PLACEHOLDER)
'''
anchor = '(Δ行 +6, ΔB +2618)\n'
assert s.count(anchor) == 1
s = s.replace(anchor, anchor + block)

# status
i0 = s.index('### 0.0'); i1 = s.index('### 0.1', i0); seg = s[i0:i1]
start = seg.index('最新 R = R2320-A'); end = seg.index('文档统计：'); end2 = seg.index('\n', end)
new_status = (
 '最新 R = R2321-A：**R2320-A 的九图次顶层值撤回（$A$ 侧类集合误记）**；正确值 $K_4:19$、$K_5:419$、$K_6:58\\,320$、$Q_3:19\\,576$、$W_5:2\\,326$、$W_4:235$、$C_5:3$、$K_{3,3}:1\\,458$、Petersen：$607\\,200$。'
 '平方零例；$c\\mid T$ 仅 $4/9$；顶层 $T_{2n-4}=c^2$ 不变（九图 $16,625,46\\,656,6\\,400,1\\,089,144,1,729,160\\,000$）。「平方不向次顶层延伸」的定性结论保留。P1a 未达成；$(U)$ 未动。\n\n'
 '结论：$T_{\\rm c}$ 顶层是单平方，次顶层无同型结构；逐壳平方路线降级，转 Gram/行列式表示（与 $\\mathcal C_\\bullet$ 同向）。$\\mathcal K$ 无一般证明。\n\n'
 '下一步（唯一）：① 搜 $T_{\\rm c}$ 的 Gram/行列式或 Schur 余表示（先 $K_4,K_5,Q_3$ 小矩阵拟合并精确验证）；② 若①两轮无纸面推进，回 R2312-A(iv) 的 $\\partial\'$ 与紧化；③ 低优先：$(U)$ 的 F24 余项定号、Cao 条件化 $\\theta$、$\\bar\\pi$ 与 $\\mathcal D$。\n\n'
 '文档统计：唯一权威 `随机图去环数.md`；每轮按 §0.5 追加。禁止整篇重写、禁清单与字节差分写入 R 块末；`doc_guard.py` 与指纹四查。'
)
seg2 = seg[:start] + new_status + seg[end2:]
s = s[:i0] + seg2 + s[i1:]

# 11.2 errata
i2 = s.index('### 11.3')
line112 = '勘误（R2321-A）：R2320-A(i)(ii) 的九图次顶层值与因子分解作废（$A$ 侧类集合误记为 $\\{a,b,c\\}$，应为 $\\{n,b,c\\}$）；正确值与判定见 R2321-A(ii)(iii)，「$c$ 整除 $5/9$」改为 $4/9$，定性结论保留。\n\n'
s = s[:i2] + line112 + s[i2:]

# 11.6 review
i3 = s.index('R2320 弧审稿结论'); i4 = s.index('\n', i3)
review = ('\nR2321 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：同轮自查撤回并给出修正值，属证据卫生级增量；结论方向未变。'
 '硬伤：① 错误源于实现层读错类集合，说明任何新计算式必须先断言 $A,B$ 的类名；② 修正值由全多项式引擎给出，已与 $K_5$ 闭式逐位对撞，但九图仍是有限门；'
 '③ 「无平方」只否方单项平方，不含平方和；④ 撤回不改变 R2318/R2319 的顶层结论；⑤ 后续引用次顶层值一律以 R2321-A(ii) 为准。')
s = s[:i4] + review + s[i4:]

tmp = P + '.tmp'
io.open(tmp, 'w', encoding='utf-8', newline='\n').write(s)
os.replace(tmp, P)
dl = s.count('\n') - old_lines; db = len(s.encode('utf-8')) - old_len
s = s.replace('(Δ行 +5, ΔB PLACEHOLDER)', '(Δ行 +%d, ΔB +%d)' % (dl, db))
io.open(P, 'w', encoding='utf-8', newline='\n').write(s)
print('OLD', old_lines, old_len, 'NEW', s.count('\n'), len(s.encode('utf-8')), 'delta', s.count('\n')-old_lines, len(s.encode('utf-8'))-old_len)
print('pipes', s.count('|'), 'dollars_even', s.count('$') % 2 == 0, 'ctrl_new', [(i,ord(c)) for i,c in enumerate(s) if ord(c)<32 and c!='\n'][:6])
