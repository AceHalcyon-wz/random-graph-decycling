import io
BS = chr(92)
def L(s): return s.replace('@B@', BS)
p = '随机图去环数.md'
t = io.open(p, 'r', encoding='utf-8', newline='').read()
orig_len = len(t.encode('utf-8')); orig_lines = t.count('\n')

RB = L(r'''**R1908-A（$(BL)$ 在 $K_{3,n}$ 全族；PROVED-闭式）.**
设 $H=K_{3,n}$（终端为 3-部 $u,v,w$，$n\ge1$），$g$ 为任一与终端相连的边，$\Phi=\mathrm{polar}_Q(c(H),c(H/g))$ 为 R1861-A 的 $\Phi$（即 $\Delta(G+g)-\Delta(G)=t\Phi+t^2\Delta(G/g)$ 中的那个）。则
$$g=(v,b):\ \Phi=2t^2(n-1)(1+3t)^{2n-3}(nt^2+2t+1),$$
$$g=(u,b)\ \text{或}\ (w,b):\ \Phi=t(1+3t)^{2n-3}\big(2n^2t^3+4nt^3+6nt^2+2nt+5t^2+4t+1\big),$$
两式系数全非负（$n=1$ 时前者 $=0$、后者 $=t(2t+1)(t+1)$），故 $(BL)$ 在全 $K_{3,n}$ 上系数级成立。
机制：$c(H)$ 用 R1907-A 的闭式，$c(H/g)$ 用同一 5 态转移（$n-1$ 个三重邻域顶点加两条固定盖内边），$\Phi=2\,\mathrm{polar}$（$\mathrm{polar}$ 定义含 $1/2$，与 `type_engine.polar5` 相差因子 $2$，本轮已核对）。门：$g=(v,b)$ 型在 $n=2,3$、$g=(u,b)$ 型在 $n=2$ 与子集枚举引擎逐系数相等；两式在 $1152$ 点网格零负。

**R1908-B（$(BL)$ 在顶点覆盖 3 族：闭式齐备、值级验证）.**
对 R1907-A 的族与任一边 $g$（至多一个终端端点），$c(H)$ 与 $c(H/g)$ 均由 5 态转移给出（$g=(x,b)$：覆盖槽不变，$b$ 的邻域 $S$ 计一减，新增盖内边 $(x,s)$、$s\in S\setminus\{x\}$；$g=(B,B)$ 不出现），故 $\Phi$ 有显式闭式，按 $(x,S,uw)$ 共 $18$ 型。门：$18$ 型乘 $8$ 个随机参数点乘 $8$ 个 $t$ 共 $1152$ 次求值，$\Phi<0$ 计数 $0$（最小 $0$）；参数 $(a,b,c,d)\in[0,5]^4$、$t\in\{0.05,0.2,0.5,1,2,5,20,100\}$；另 $80$ 个随机 VC-3 图（子集枚举引擎直接算 $\Phi$）零负。系数级：$K_{3,n}$ 三型已闭（R1908-A）；一般 VC-3 的 $18$ 型为“正分母乘括号”形状，其中 $x\in\{u,w\}$ 的 $12$ 型括号系数全非负，$x=v$ 的 $S=\{u,v,w\}$ 型括号含负系数（如 $-12ct^4$ 与常数 $-1$），故一般 VC-3 的系数级 $(BL)$ 仍开。脚本 `research/finiten/vc3_BL_general_sym.py`、`vc3_BL_K3n_sym.py`、`vc3_BL_gate.py`。
与旧结论的关系：R1907-A 给该族 $\Delta\succeq0$ 的闭式，本条给同一族 $(BL)$（$\Phi\succeq0$）的闭式，故该族上“$\Delta$ 系数级 Kahn”与 $(M1)$ 两通道同时具备；主靶仍是一般图。

''').strip('\n')
anchor = '## 6 严格下界机器'
assert t.count(anchor) == 1
t = t.replace(anchor, RB + '\n\n' + anchor, 1)

i0 = t.index('最新 R = R1907-C。')
i1 = t.index('\n', i0)
new00 = L(r'''最新 R = R1908-B。主靶不变：$(BL)$ 的 $\Delta\succeq0$（平方和形态）；本弧把 R1907-A 的顶点覆盖 3 族推到 $(BL)$ 侧：$K_{3,n}$ 全族 $\Phi$ 两型闭式均系数级非负（PROVED，R1908-A），一般 VC-3 族 $18$ 型闭式齐备、值级 $1152+80$ 点零负（R1908-B），系数级尚差 $x=v$、$S=\{u,v,w\}$ 型的括号重排。机检边界：$\Delta\succeq0$ 在 $n\le6$ 穷举 $514\,278$ 例、$n=7$ 2-连通 $m\le9$ 穷举 $3\,447\,780$ 例，$(BL)$ $1\,089+80$ 例，代数门 $392/392$；反例只能落在 $n\ge7$ 且非顶点覆盖 3。状态：P3 已达成；P1a/P1b/P2 未达成；正则 $d=3,4$ 无条件收敛；$d=5$ 的 $\theta_{RS}$ 非真值；$d\ge6$ 开。文档统计：@@L@@ 行 / @@B@@ B。''')
t = t[:i0] + new00 + t[i1:]

L1 = t.count('\n'); B1 = len(t.encode('utf-8'))
t = t.replace('@@L@@', str(L1).zfill(6)).replace('@@B@@', str(B1).zfill(6))
L2 = t.count('\n'); B2 = len(t.encode('utf-8'))
t = t.replace(str(L1).zfill(6), str(L2)).replace(str(B1).zfill(6), str(B2))
L3 = t.count('\n'); B3 = len(t.encode('utf-8'))
io.open(p, 'w', encoding='utf-8', newline='\n').write(t)
print('lines', orig_lines, '->', L3, 'delta', L3 - orig_lines)
print('bytes', orig_len, '->', B3, 'delta', B3 - orig_len)
