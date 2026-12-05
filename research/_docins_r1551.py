
import io, shutil, datetime, re
p = '随机图去环数.md'
bak = 'logs/backups/随机图去环数.md_pre_r1551_' + datetime.datetime.now().strftime('%Y%m%d_%H%M%S') + '.md'
shutil.copy2(p, bak)
s = io.open(p, encoding='utf-8', newline='').read()
lines = s.split('\n')
SEC = ["**R1551-A（环族闭式；`COMPUTATIONALLY_VERIFIED`，$n\le12$ 全类型）** 设 $C_n$ 上四终端按循环序为 $t_0,t_1,t_2,t_3$、四段间隔 $g_1,g_2,g_3,g_4$（$\sum g_i=n$），引擎配对 $\{t_0,t_1\},\{t_2,t_3\}$（邻接型）。若 $g_1=g_3=1$（两条配对各是一条环边），则对任意 $g_2,g_4\ge1$ 有 $N=t^{n-2}(1+t)^{n-2}$、$X=-t^{n-2}$、$R=t^{n-2}\big((1+t)^{n-2}-t^{n-2}\big)$。数值：$n=5..12$ 的 $\sum(n-3)=44$ 个类型逐系数零失配；$N$ 与 §4.7 的 $\Delta_{C_n}$ 逐系数相同，$R=\Delta_{C_n}-t^{2n-4}$；$X^2/\Delta=(t/(1+t))^{n-2}$（与 GAP-69 的锐利性一致）。另 $n\le12$ 全部 $494$ 个类型（含交叉配对）$R$ 系数全非负。脚本 `research/r1551a_round.py`、`r1551b_cycles2.py`（JSON `research/r1551a_cycles.json`）。","**R1551-B（重构 $R=\Delta_{ef}-X^2$ 与强度校准；`PROVED` 两行 $+$ 战略 no-go）** 由 R1549-A 的幽灵边恒等式 $N=Z_{10}Z_{01}-Z_{00}Z_{11}=\Delta_{ef}$（即 R1220(a) 的经典 Rayleigh 差）及 $R=N-X^2$ 立得 $R=\Delta_{ef}-X^2$，$X=Z_{D_1}-Z_{D_2}$。以森林测度 $\mu$（$\mu(F)\propto t^{|F|}$）、$p_\pi=Z_\pi/Z$ 得 $R/Z^2=-\mathrm{Cov}_\mu(\mathbf 1_{u\nsim v},\mathbf 1_{a\nsim b})-(p_{D_1}-p_{D_2})^2$，故 $R\ge0\iff -\mathrm{Cov}_\mu(\mathbf 1_{u\nsim v},\mathbf 1_{a\nsim b})\ge(p_{D_1}-p_{D_2})^2$。**(i)** $R\ge0$ 严格强于 Kahn $k{=}2$（后者只要求 $-\mathrm{Cov}\ge0$）；结合 R1220(a)（$\Delta_{ef}\ge0\iff$ Kahn 逐字等价）得 **R-路线严格强于 Kahn 猜想**：GAP-64/67/68/70 的系数级蓝图继承 `BLOCKED-BY-OPEN-CONJECTURE(Kahn)` 标签，不可能在不动 Kahn 的前提下闭合。**(ii)** 新可攻结构：$X$ 只是两个单项 $Z_\pi$ 之差（$D_1=(0,1,0,1)$、$D_2=(0,1,1,0)$），右边是平方，形态为「负相关 $\ge$ 不对称差的平方」（Bell/CHSH 型）；$X\equiv0$ 时退化为 Kahn。**(iii)** 合规再定标三条：值级单点 $t=e^{\beta^*}$（带 $e^{o(n)}$ 松弛）／仅对实际出现的硬核族证不等式／走 GAP-11/35/42 的构造—熵与剖面路线。","**R1551-C（结构性反例搜捕；`COMPUTATIONALLY_VERIFIED`，零反例）** 对硬核族逐个取 4-终端放置（终端对 $=$ 两条指定边）算 $R$ 的系数：$K_4$ 沿边胶合（$n{=}6,m{=}11$）$15$ 个放置、三 $K_4$ 链（$n{=}8,m{=}16$）$10$ 个、梯图 $L_4,L_5,L_6$ 各 $6$ 个、轮图 $W_5,W_6,W_7$、$K_{3,3}$（$15$ 个）、$K_5$（$5$ 个）、$\Theta_{2,2,2}/\Theta_{2,2,3}/\Theta_{2,3,4}/\Theta_{3,3,3}/\Theta_{2,4,5}$ 各 $4$ 个 —— 全部零负系数。即 R1207-E/CL-a′ 的 $K_4$ 胶合病态族在 $R$（而非 CROSS/$\Delta$）口径下亦非负；$R<0$ 至今无例（$n\le12$、$m\le16$）。脚本 `research/r1551c_hunt.py`（JSON `research/r1551c_hunt.json`）。","**R1551-D（顶阶系数的矩阵树表示；`PROVED`（引用矩阵-森林定理与 Chaiken all-minors）$+$ 数值 $222/222$、$215/215$）** 记 $p:=[t^{n-2}]Z_{\neg X}$、$q:=[t^{n-2}]Z_{\neg Y}$、$b:=[t^{n-3}]Z_{\mathrm{BAD}}$、$\tau:=[t^{n-1}]Z$（生成树数）、$x:=[t^{n-2}]X$，$L$ 为图 Laplacian、$V$ 为顶点集。则 (a) $p=\det L[V\setminus\{u,v\}]$、$q=\det L[V\setminus\{a,b\}]$（矩阵-森林定理的 2-分量森林计数；$222/222$）；(b) $x=\det L[V\setminus\{u,v\},\,V\setminus\{a,b\}]=\#D_1-\#D_2$（Chaiken all-minors 的**补集**形态，带符号 2-分量森林计数；$222/222$，符号为正）；(c) $[t^{2n-4}]N=pq-\tau b$、$[t^{2n-4}]R=pq-\tau b-x^2$（$215/215$，限 $p,q\ne0$ 情形）。**推论**：$R\ge0$ 的顶阶必要条件为纯矩阵树不等式 $pq-\tau b\ge x^2$（生成树数 $\times$ 3-森林计数 $\ge$ 全-minor 行列式的平方），数值零反例。这把 $R\ge0$ 的**最高阶**部分与 Kahn 无关地分离出来，即 §4.5 路线 (iv)（近 UST／$1/t$ 决定性）的具体入口。脚本 `research/r1551g_topcoeff.py`、`r1551e_mt.py`。","**审稿结论（R1551 里程碑）** （i）**战略判决（最重要）**：R-路线 $=$ Kahn $k{=}2$ 的严格强化（R1551-B），故 GAP-64/67/68/70 的系数级蓝图与 GAP-39/43 同级，标 `BLOCKED-BY-OPEN-CONJECTURE(Kahn)`；后续资源转向值级单点／硬核族专用／构造—熵路线。（ii）**新入口**：顶阶有矩阵树表示且给出可独立攻击的矩阵树不等式 $pq-\tau b\ge x^2$（R1551-D）。（iii）**硬伤**：顶阶以下无矩阵树表示；环族闭式只覆盖两次邻接配对；反例搜捕仍是计算级。（iv）下一动作：对 $n=20$–$40$ 稀疏随机图用 $\mathrm{poly}(n)$ 的矩阵树计算检验 $pq-\tau b\ge x^2$（突破 $2^m$ 枚举限制）；若恒成立，试 LGV/Cauchy–Binet 型证明。"]
GAP = ["| GAP-71 | **R-路线 $=$ Kahn 的严格强化（R1551-B）**：$R=\Delta_{ef}-X^2$ 且 $\Delta_{ef}\ge0\iff$ Kahn，故 $R\ge_{\rm coeff}0$ 的删-缩蓝图（GAP-64/67/68/70）严格强于 Kahn，不能在不动 Kahn 的前提下闭合 | `BLOCKED-BY-OPEN-CONJECTURE(Kahn)` | 只再做三件事：值级单点 $t=e^{\beta^*}$、硬核族专用不等式、构造—熵／剖面路线（GAP-11/35/42） |","| GAP-72 | **顶阶矩阵树不等式** $pq-\tau b\ge x^2$（R1551-D）：$p,q$ 为 2-分量森林计数（Laplacian 主余子式），$x$ 为全-minor 带符号 2-森林计数，$\tau$ 为生成树数，$b=[t^{n-3}]Z_{\rm BAD}$；数值零反例但无证明 | OPEN | 先用 $\mathrm{poly}(n)$ 矩阵树计算测 $n=20$–$40$；再试 LGV/Cauchy–Binet 与全正性（TP2） |"]
HARD = ["| **H-ba** | R-路线严格强于 Kahn $k{=}2$（R1551-B：$R=\Delta-X^2$，$\Delta\ge0\iff$ Kahn） | GAP-64/67/68/70 降级为 `BLOCKED-BY-OPEN-CONJECTURE(Kahn)`；系数级蓝图不可达 |","| **H-bb** | 矩阵树表示只覆盖最高阶 $[t^{2n-4}]$（R1551-D）；顶阶以下 $X,N,R$ 无行列式／全-minor 表示（呼应 T16：4-终端划分非行列式对象） | 中低阶只能靠计算或新的代数工具 |","| **H-bc** | 环族闭式只覆盖 $g_1=g_3=1$（两次邻接配对）；交叉配对仅有不可约全正多项式；反例搜捕与 $215/215$ 均为计算级 | 只能作登记事实，不作证明链节点 |"]
LED = ["| R1551-A | 环族闭式（$g_1=g_3=1$）：$N=t^{n-2}(1+t)^{n-2}$、$X=-t^{n-2}$、$R=t^{n-2}((1+t)^{n-2}-t^{n-2})$；$n\le12$ 全类型 $494$ 例零反例 | `COMPUTATIONALLY_VERIFIED`｜`r1551a_round.py`、`r1551b_cycles2.py` |","| R1551-B | 重构 $R=\Delta_{ef}-X^2$ 与概率形态；R-路线严格强于 Kahn ⟹ GAP-64/67/68/70 继承 BLOCKED 标签；合规再定标三条 | `PROVED`（两行）+ 战略判决｜`r1547c_ident.py`、`r1549a_rayleigh.py` |","| R1551-C | 硬核族 4-终端放置反例搜捕（$K_4$ 胶合／三 $K_4$ 链／梯／轮／$K_{3,3}$／$K_5$／theta）：$R$ 零负系数 | `COMPUTATIONALLY_VERIFIED`｜`r1551c_hunt.py` |","| R1551-D | 顶阶矩阵树表示：$p,q$ 主余子式、$x$ 全-minor 带符号 2-森林计数、$[t^{2n-4}]R=pq-\tau b-x^2$；顶阶必要条件 $pq-\tau b\ge x^2$（$222/222$、$215/215$） | `PROVED`（引用）+ 数值｜`r1551g_topcoeff.py`、`r1551e_mt.py` |"]
APPB = ["| D-216 | **矩阵-森林定理的指标集是补集**：$\#\{2\text{-分量生成森林}:u\nsim v\}=\det L[V\setminus\{u,v\}]$，不是 $2\times2$ 主子式 $\det L[\{u,v\}]$（后者在 $n{=}5$ 例给 $11$ vs 真值 $5$） | 任何矩阵树型断言先核补集口径 |","| D-217 | **all-minors 的补集形态**：$x=\#D_1-\#D_2=\det L[V\setminus\{u,v\},\,V\setminus\{a,b\}]$（自然序、符号 $+$，$222/222$）；直接 $2\times2$ minor $\det L[\{u,v\},\{a,b\}]$ 恒错 | 4-终端带符号 2-森林计数可行列式化 |","| D-218 | **$Z_{\rm BAD}$ 的最高次是 $n-3$**（BAD 划分至少 3 块）⟹ $[t^{2n-4}](ZZ_{\rm BAD})=\tau\,[t^{n-3}]Z_{\rm BAD}$；误用 $[t^{n-2}]$ 使 $215/215$ 全失配 | 顶阶系数记账必须先定次数 |","| D-219 | **$Z_{\rm BAD}$ 恰含 $5$ 个划分**（不是 $6$ 或 $8$）：条件为 $p_0\ne p_1\wedge p_2\ne p_3\wedge(p\ne D_1)\wedge(p\ne D_2)$ | 集合枚举须用定义式而非目测 |","| D-220 | **`write` 要求先 `read`**：先 `cat > f << EOF` 造出空壳文件后，`write` 报 `file has not been read`；改法为先 `read` 或直接 heredoc 写全文 | 大脚本一律 heredoc 一次写成 |"]
i46 = [i for i, l in enumerate(lines) if l.startswith('### 4.6')]
assert len(i46) == 1, i46
ig = [i for i, l in enumerate(lines) if l.startswith('| GAP-')]
assert ig, 'no gap'
ih = [i for i, l in enumerate(lines) if re.match(r'^\| \*\*H-a[a-z]\*\* \|', l)]
assert ih, 'no hard'
il = [i for i, l in enumerate(lines) if l.startswith('| R1550-A |')]
assert len(il) == 1
ia = [i for i, l in enumerate(lines) if l.startswith('| D-215 |')]
assert len(ia) == 1
ops = []
ops.append((max(ig) + 1, [''] + GAP))
ops.append((max(ih) + 1, HARD))
ops.append((il[0] + 1, LED))
ops.append((ia[0] + 1, APPB))
ops.append((i46[0], SEC + ['']))
for idx, blk in sorted(ops, key=lambda t: -t[0]):
    lines[idx:idx] = blk
s2 = '\n'.join(lines)
n_before = s.count('R1531–R1550')
s2 = s2.replace('R1531–R1550', 'R1531–R1551')
io.open(p, 'w', encoding='utf-8', newline='').write(s2)
# checks
L2 = s2.split('\n')
odd = [i + 1 for i, l in enumerate(L2) if l.count('$') % 2 == 1]
print('lines', len(L2), 'bytes', len(s2.encode('utf-8')))
print('R1551 entries', len([l for l in L2 if l.startswith('**R1551-')]))
print('review R1551', len([l for l in L2 if l.startswith('**审稿结论（R1551')]))
print('GAP-71/72', len([l for l in L2 if l.startswith('| GAP-71')]), len([l for l in L2 if l.startswith('| GAP-72')]))
print('H-b', len([l for l in L2 if re.match(r'^\| \*\*H-b[a-c]\*\* \|', l)]))
print('ledger R1551', len([l for l in L2 if l.startswith('| R1551-')]))
print('appB D-216..220', len([l for l in L2 if re.match(r'^\| D-2(1[6-9]|20) \|', l)]))
print('index R1531-R1551 count', s2.count('R1531–R1551'), 'replaced', n_before)
print('odd-dollar lines', odd[:6], 'n=', len(odd))
print('backup', bak)

