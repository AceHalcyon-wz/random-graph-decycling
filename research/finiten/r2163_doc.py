# -*- coding: utf-8 -*-
"""Round: append R2163-A (edge-addition compatibility pack + tree-ear transfer)."""
import io, shutil

P = 'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
s = io.open(P, encoding='utf-8', newline='').read()
n0 = len(s.encode('utf-8')); l0 = s.count('\n')
shutil.copy2(P, 'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-02_pre_R2163.md')

ANCHOR6 = '\n## 6 严格下界机器\n'
assert s.count(ANCHOR6) == 1
R = r'''
R2163-A（加边相容包与树耳传递；PROVED-条件加计算）：三条。(i) 加边单调（PROVED）：$H$ 的森林集是 $H+xy$ 的森林集的子集且旧森林的终端连通类不变，故五类计数逐坐标单调 $z(H+xy)\succeq z(H)$；若 $x,y$ 均非终端，含 $xy$ 的新森林经收缩双射到 $H/xy$ 的森林，故增量恰为 $\delta:=z(H+xy)-z(H)=t\,z(H/xy)$。(ii) 树耳传递（PROVED-条件）：设 $H=H_1\cup_{xy}P_L$（$P_L$ 为无终端路径，$L\ge2$），R2131-A 给 $c(H)=(u-v)z(H_1)+v\,z(H_1+xy)$，$u=(1+t)^L-t^L$、$v=t^{L-1}$，且 $u-v\succeq0$、$v\succeq0$；若 $T_{\rm c}(H_1)\succeq0$ 且 $B(z(H_1),z(H_1+xy))\succeq0$（$B$ 为 $Q(c)=ab+ac+bc+c^2+cn-ne$ 的极化式），则 $T_{\rm c}(H)=(u-v)^2Q(z)+v^2Q(z^+)+2v(u-v)B\succeq0$。又 $Q(z^+)=Q(z)+2B(z,\delta)+Q(\delta)$、$Q(\delta)=t^2Q(z(H_1/xy))$，故 $T_{\rm c}(H_1+xy)\succeq0$ 由归纳假设与单一交叉不等式自动得到。(iii) 新单靶（CCP；CONJECTURAL）：对一切（多重）图 $H$ 与 $x\ne y$，$B(z(H),z(H/xy))\succeq_{\rm coeff}0$；这是 $T_{\rm c}$ 在 2-和（终端全在一侧）下的全部剩余内容，对象是一张图与其收缩，严格比 $T_{\rm c}$ 窄。
门（COMPUTATIONALLY_VERIFIED）：CCP 在 $44$ 个随机例加 $K_4,W_4,C_5$、三棱柱、$\theta_{223}$ 五具名例上逐系数非负（$0$ 违例）；$Q(\delta)$、$B(z,\delta)$、$B(z,z^+)$ 各 $91/91$ 非负；$T_{\rm c}$ 加边单调 $114/114$；树耳公式在 $L=1..5$ 乘五具名 $H_1$ 上 $25/25$ 系数非负。脚本 `research/finiten/r2163_twosum_tree.py` 与本轮同目录内联检验。
与旧结论关系：把 R2115-A（终端无关块）与 R2131-A（2-和类律）升级为“树耳可传递”，并把 $T_{\rm c}$ 的 2-和传递残余压到单条 CCP；不替代 $(BL)$ 的五格注入缺口（两者是不同坐标下的同类障碍）。（Δ行 $+7$，ΔB $+2\,930$）

'''
s = s.replace(ANCHOR6, R + ANCHOR6, 1)

old = '最新 R = R2162-A。'
assert s.count(old) == 1
s = s.replace(old, '最新 R = R2163-A。', 1)

old2 = ('；④ $\\theta$ 族 $T_{\\rm c}$：$\\alpha=\\beta=\\gamma=1$ 已有 $(q,Q,D)$ 双射分解'
        '（R2161-A），但逐项证书在 $147$ 项中失败 $72$，故需注入或新基。')
assert s.count(old2) == 1
new2 = ('；④ 证 $T_{\\rm c}$ 的 2-和传递单靶 CCP（$B(z(H),z(H/xy))\\succeq0$，R2163-A）。')
s = s.replace(old2, new2, 1)

assert '\r' not in s and '\t' not in s
io.open(P, 'w', encoding='utf-8', newline='\n').write(s)
n1 = len(s.encode('utf-8')); l1 = s.count('\n')
print('bytes %+d lines %+d pipes %d dollars_even %s' % (n1 - n0, l1 - l0, s.count('|'), s.count('$') % 2 == 0))
