import io
BS = chr(92)
def L(s): return s.replace('@B@', BS)
p = '随机图去环数.md'
t = io.open(p, 'r', encoding='utf-8', newline='').read()
orig_len = len(t.encode('utf-8')); orig_lines = t.count('\n')

RB = L(r'''**R1916-A（VC-4 的 $\Delta$ 不能经 5 型投影降维；PROVED-线性代数 no-go）.**
盖点 $\{u,v,w,z\}$、终端 $u,v,w$、$uv,vw\notin E$ 的 VC-4 转移有 $15$ 态；$5$ 型投影 $L$（按限制到 $\{u,v,w\}$ 的划分求和，$\mathrm{rank}\,L=5$）。对每个允许邻域 $S$（$S$ 不含 $\{u,v\}$ 与 $\{v,w\}$）在 $t\in\{1/2,1,2,3\}$ 上核验 $\mathrm{rank}\,[L;\,LM_S]$：$S\in\{\varnothing,\{u\},\{v\},\{w\},\{z\}\}$ 给 $5$（平凡，单点只做缩放），而 $S\in\{\{u,w\},\{u,z\},\{v,z\},\{w,z\},\{u,w,z\}\}$ 给 $7$ 或 $10$。故不存在 $5\times5$ 矩阵 $N_S$ 使 $LM_S=N_SL$：VC-4 的 $\Delta$ 不可能像 VC-3 那样压成 $5$ 态自治系统。
后果：一般 VC-4 族的 $\Delta\succeq0$ 必须动用满 $15$ 态（或另立结构），这解释了 R1910-A 的闭式为何只在 $K_{4,n}$ 这种单参数族上可行；该一般族仍 OPEN。门：$10$ 个允许型乘 $4$ 个 $t$ 的秩核算，落盘 `decycling_results/vc4_lumping.json`。脚本 `research/finiten/vc4_lumping.py`。
与旧结论的关系：给 R1909-A 的转移框架补一条“投影不可约化”的边界；VC-3 可闭合、VC-4 一般族不可，两者分界在 $z$ 与其它盖点的耦合上。

''').strip('\n')
anchor = '## 6 严格下界机器'
assert t.count(anchor) == 1
t = t.replace(anchor, RB + '\n\n' + anchor, 1)

i0 = t.index('最新 R = R1915-A。')
i1 = t.index('\n', i0)
new00 = L(r'''最新 R = R1916-A。主靶不变：$(BL)$ 的 $\Delta\succeq0$（平方和形态）；本弧给结构 no-go：VC-4 的 $5$ 型投影不是集总（$\mathrm{rank}[L;LM_S]$ 由 $5$ 升到 $7$ 或 $10$），故 VC-4 一般族不能压成 $5$ 态自治系统，其 $\Delta\succeq0$ 仍 OPEN；已闭合者为 VC-3 全族、$K_{4,n}/K_{5,n}/K_{6,n}$ 与 $(BL)$ 的 $K_{3,n}/K_{4,n}$。机检边界：$\Delta\succeq0$ 在 $n\le6$ 穷举 $514\,278$ 例、$n=7$ 2-连通 $m\le9$ 穷举 $3\,447\,780$ 例，$(BL)$ $1\,089+80$ 例，代数门 $392/392$；反例只能落在 $n\ge7$ 且非顶点覆盖 3。状态：P3 已达成；P1a/P1b/P2 未达成；正则 $d=3,4$ 无条件收敛；$d=5$ 的 $\theta_{RS}$ 非真值；$d\ge6$ 开。文档统计：{{LNN}} 行 / {{BNN}} B。''')
t = t[:i0] + new00 + t[i1:]

L1 = t.count('\n'); B1 = len(t.encode('utf-8'))
Ln = len(str(L1)); Bn = len(str(B1))
for _ in range(3):
    Bfin = B1 - 7 - 7 + Ln + len(str(Bn))
    if len(str(Bfin)) == len(str(Bn)):
        Bn = Bfin; break
    Bn = Bfin
t = t.replace('{{LNN}}', str(L1)).replace('{{BNN}}', str(Bn))
B2 = len(t.encode('utf-8')); L2 = t.count('\n')
assert B2 == Bn, (B2, Bn)
io.open(p, 'w', encoding='utf-8', newline='\n').write(t)
print('lines', orig_lines, '->', L2, 'delta', L2 - orig_lines)
print('bytes', orig_len, '->', B2, 'delta', B2 - orig_len)
print('pipes', t.count('|'))
