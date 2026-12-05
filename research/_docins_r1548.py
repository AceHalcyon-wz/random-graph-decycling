# -*- coding: utf-8 -*-
import io, json, os, shutil, time, sys
BASE = os.path.dirname(os.path.abspath(__file__))
os.chdir(os.path.dirname(BASE))
DOC = '随机图去环数.md'
# ---- load cycle results for exact numbers
d = json.load(io.open(os.path.join(BASE,'decycling_results','finiten','r1548a_cycles2.json'),'r',encoding='utf-8'))
tot = sum(len(v) for v in d.values())
neg = 0; per = {}
for n,rows in d.items():
    negn = sum(1 for r in rows if any(c<0 for c in r['R']))
    neg += negn; per[n] = (len(rows), negn)
print('cycles: total', tot, 'neg', neg, 'per', per)
# ---- read doc
path = DOC
src = io.open(path, 'r', encoding='utf-8', newline='').read()
lines = src.split('\n')
BT = chr(96)

def R1548(tot, per):
    return f"""**R1548-A（四终端环族的 $R$ 因子化与闭式；{BT}COMPUTATIONALLY_VERIFIED{BT}，$n\\le 10$ 全类型）**：环 $C_n$ 上四个终端按循环序排列、间隔 $(g_1,g_2,g_3,g_4)$（$\\sum g_i=n$，$g_i\\ge1$），配对分两类：**邻接型** $\\{{(t_0,t_1),(t_2,t_3)\\}}$（内部间隔为 $g_1,g_3$）与**交叉型** $\\{{(t_0,t_2),(t_1,t_3)\\}}$。全部 $(n,g,\\text{{配对}})$ 类型（$n\\le10$，共 $\\mathbf{{{tot}}}$ 例）**逐系数零负**：$R\\ge_{{\\rm coeff}}0$（每例负系数计数 $[{', '.join(str(per[k][1]) for k in sorted(per,key=int))}]$ 于 $n=4,\\ldots,10$）。结构事实：

(i) **邻接型完全因子化**：$R=t^a(2t+1)^b(3t^2+3t+1)^c(t^2+t+1)^d(2t^2+2t+1)^e(5t^4+10t^3+10t^2+5t+1)^f\\cdots$（全部因子系数非负；注意 $3t^2+3t+1=(1+t)^3-t^3$、$5t^4+10t^3+10t^2+5t+1=(1+t)^5-t^5$）。

(ii) **连续终端闭式（邻接型，$g=(1,1,1,n-3)$）**：$R_{{C_n}}=t^{{n-2}}\\big((1+t)^{{n-2}}-t^{{n-2}}\\big)$（$n=5,6,7,8$ 逐系数核对；与 §4.7 的 $\\Delta_{{C_n}}(t)=t^{{n-2}}(1+t)^{{n-2}}$ 恰差一个顶端项 $-t^{{2n-4}}$——与 R1547-B 的 $C_6$ 例 $R=[0,0,0,0,1,4,6,4]$ 一致）。

(iii) **交叉型**：$R=t^2(2t+1)^k\\cdot P(t)$，$P$ 不可约且系数全正（$n=7$ 例：$P=37t^7+122t^6+194t^5+185t^4+113t^3+44t^2+10t+1$）。

意义：环族是 GAP-68 硬核内唯一可**完全手算**的族，给出删-缩归纳的基例与「被消去项」的锐利形态。脚本 {BT}research/r1548a_cycles2.py{BT}、{BT}research/r1548a_cycles.json{BT}、{BT}research/r1548a_cycles2.json{BT}。"""

def R1549():
    return f"""**R1549-A（路线对齐：R-残差路线的 $N$ 就是 §2 的补偿不等式；幽灵边恒等式；{BT}PROVED{BT}-三行）**：设 $G$ 为四终端图（引擎标签 $0\\equiv u,1\\equiv v,2\\equiv a,3\\equiv b$），$Z^{{\\rm gh}}_G(t;x,y)$ 为在 $G$ 上再添两条**幽灵边** $\\{{u,v\\}}$（权 $x$）、$\\{{a,b\\}}$（权 $y$）后的总森林生成函数（真实边权皆 $t$）。则

(1) $\\partial_xZ^{{\\rm gh}}\\vert_{{x=0}}=\\sum_{{F:\\,u\\nsim v}}t^{{\\vert F\\vert}}=Z_{{\\neg X}}$，同 $y$ 给 $Z_{{\\neg Y}}$；

(2) $\\partial_x\\partial_yZ^{{\\rm gh}}\\vert_{{x=y=0}}=\\sum_{{F:\\,F\\cup\\{{uv,ab\\}}\\text{{ 仍为森林}}}}t^{{\\vert F\\vert}}=Z_{{\\neg X\\wedge\\neg Y}}-Z_{{D_1}}-Z_{{D_2}}=Z_{{\\rm BAD}}$（加两幽灵边成环 $\\iff$ 出现 $D_1$ 或 $D_2$ 型交叉连通）$\\Longrightarrow$ 顶点恒等可写成 $Z^{{\\rm gh}}=Z+xZ_{{\\neg X}}+yZ_{{\\neg Y}}+xyZ_{{\\rm BAD}}+O(x^2,y^2)$；

(3) 故 $N=Z_{{\\neg X}}Z_{{\\neg Y}}-ZZ_{{\\rm BAD}}=\\big[(\\partial_xZ^{{\\rm gh}})(\\partial_yZ^{{\\rm gh}})-Z^{{\\rm gh}}\\partial_x\\partial_yZ^{{\\rm gh}}\\big]\\big\\vert_{{x=y=0}}$，即**幽灵权取 $0$ 处的 Rayleigh 差**。

$\\Longrightarrow$ **记号对齐（重要，防止重复推导）**：§4.5 的 R1531–R1550 路线所处理的 $N$ 与 §2 的补偿不等式、R1207-A/B（双幽灵边恒等式 + Rayleigh 等价）是**同一个量**；$X=Z_{{D_1}}-Z_{{D_2}}$ 是有符号交叉项，$R=N-X^2$ 是比 $N\\ge0$ **更强**的新命题（$C_6$：$X=-t^4$，$N=R+t^8$）。文献侧（lit-hunter 报告，{BT}research/notes_r1543_negdep.md{BT}）：值级 $N(t)\\ge0$ 在 HPP 图类上是 Choe–Wagner 2006，一般图即 Kahn 猜想 $k{{=}}2$（仍开）；uniform 规范的**系数级** $R\\ge_{{\\rm coeff}}0$ 属 R1211 家族（无已知定理）。"""

def R1550():
    return f"""**R1550-A（EC-1：$M_N\\ge_{{\\rm coeff}}0\\Rightarrow M_R\\ge_{{\\rm coeff}}0$；{BT}COMPUTATIONALLY_VERIFIED{BT}，独立 $2048$ 边 + 队友 $50981$ 边零反例）**：对可用边 $e$（至多一个终端端点）记移位删-缩增量 $M_R(e)=(R(H)-R(H-e)-t^2R(H/e))/t$、$M_N(e)$ 同法（R1540-A 移位），有恒等式 $M_R=M_N-2X(H-e)X(H/e)$。**EC-1（猜想）**：$M_N(e)\\ge_{{\\rm coeff}}0\\Rightarrow M_R(e)\\ge_{{\\rm coeff}}0$。证据：（a）本轮独立复算 $n=5$ 全枚举 $960$ 图 / $2048$ 可用边：坏 $M_R$ 共 $64$ 条，**全部 $M_N$ 含负系数**（$64/64$）；$M_N\\ge_{{\\rm coeff}}0$ 的 $1952$ 条边中坏边 $0$；恒等式失配 $0$；且每图都同时有「好边」与「$M_N\\ge0$ 边」。（b）队友 edge-char（{BT}research/notes_r1543_edgechar.md{BT}）：$6501$ 图 / $50981$ 可用边 / $1196$ 坏边，坏边 $1196/1196$ 全在 $M_N$ 负域，$M_N\\ge0\\Rightarrow M_R\\ge0$ 零反例；$6500/6501$ 图存在 $M_N\\ge0$ 边（唯一例外由桥/叶规则立刻解决）。

**归约（新）**：$\\mathrm{{NOGOOD}}=0$（GAP-67/68）$\\Longleftarrow$ (i) EC-1 $+$ (ii) $\\exists$ 可用边 $e$ 使 $M_N(e)\\ge_{{\\rm coeff}}0$。二者都只在 $M_N$ 侧，比原「好边存在性」少一个 $X^2$ 项。**最小坏边例**（$n=5$，$K_{{2,3}}$ 型）：终端 $\\{{0,1,2,3\\}}$、非终端 $4$、$E=\\{{(0,3),(0,4),(1,3),(1,4),(2,3),(2,4)\\}}$，可用边仅 $(0,4),(1,4),(2,4)$，其中 $(0,4),(1,4)$ 坏（$M=[0,0,1,2,-1]$）、$(2,4)$ 好（$M=[0,0,2,4]$）。**分层经验判据 L1–L5**（桥 / NT-T 叶 / NT-T 端点非终端度 $\\le2$ / NT-NT $\\min$度 $\\le2$；$d_T(\\text{{partner}}(t))>d_T(t)$；$X_1,X_2$ 双负；单侧 $X\\equiv0$；双非负）按层取首条命中边：$6501$ 图 **$0$ 失败**（覆盖 $94.6\\%$）——但仅为经验判据；**纯度数型规则已知失败 $1$–$6$ 次**（与 GAP-67 一致）。脚本 {BT}research/r1550a_ec1.py{BT}、{BT}research/r1543_edgechar.py{BT}。"""

def REVIEW():
    return f"""**审稿结论（R1548–R1550 里程碑，短）**：增量 $=$ ① 环族 $R$ 的完全因子化与连续终端闭式（$n\\le10$ 全类型零负系数，基例可用）；② **路线对齐**：R-残差路线的 $N$ 经幽灵边恒等式就是 §2 补偿不等式 / R1207-A/B 对象，$R=N-X^2$ 是严格强化——消除「两条独立路线」的错觉，文献定位明确（值级 $=$ Choe–Wagner 2006/Kahn，系数级 $=$ R1211 家族，均无已知定理）；③ **EC-1 归约**：$\\mathrm{{NOGOOD}}=0$ 拆成「EC-1」+「$\\exists e:M_N(e)\\ge_{{\\rm coeff}}0$」两个 $M_N$ 侧命题（坏边全在 $M_N$ 负域）。硬伤：① EC-1 无证明（仅 $53000+$ 边零反例）；② L1–L5 只是经验判据，不得入证明链；③ 环族闭式仅连续终端有闭式，其余为因子化观察。"""

def gap70():
    return f"""| GAP-70 | **EC-1 与 $M_N$ 侧存在性**：证 (i) $M_N\\ge_{{\\rm coeff}}0\\Rightarrow M_R\\ge_{{\\rm coeff}}0$（等价地 $2X(H-e)X(H/e)$ 的负部被 $M_N$ 支撑吸收；$2048+50981$ 边零反例）；(ii) $\\exists$ 可用边 $e$：$M_N(e)\\ge_{{\\rm coeff}}0$（$n=5$：$960/960$ 图；队友 $6500/6501$，唯一例外由桥/叶规则解决）$\\Longrightarrow$ $\\mathrm{{NOGOOD}}=0$ $\\Longrightarrow$ $(L)$ 归纳闭合 | **OPEN（本轮归约）** | 先证"桥/叶边 $M_N\\ge0$"（R1541-B/R1544-A 的 $M_N$ 版本），再攻 2-连通硬核；EC-1 用 $M_R=M_N-2X_1X_2$ 的支撑配对 |"""

def harms():
    return [
      f"""| **H-ax** | EC-1（$M_N\\ge_{{\\rm coeff}}0\\Rightarrow M_R\\ge_{{\\rm coeff}}0$）无证明，仅 $53000+$ 边零反例（R1550-A） | 不得把 EC-1 当定理；证明链最多写到"$\\mathrm{{NOGOOD}}=0$ 归约到 GAP-70" |""",
      f"""| **H-ay** | 路线重复风险：R1531–R1550 的 $N$ 经 R1549-A 幽灵边恒等式即 R1207-A/B 对象（$R=N-X^2$ 才是新增） | 正文须统一记号，禁止把 R-路线写成"独立于 §2 的第二条路线" |""",
      f"""| **H-az** | 环族闭式仅覆盖「连续终端 + 邻接配对」（R1548-A(ii)）；其余 $n\\le10$ 类型只有因子化观察 | 引用环族结论须注明间隔型与配对型；不得外推到一般终端放置 |""",
    ]

def ledger():
    return [
      f"""| R1548-A | 四终端环族 $R$ 的完全因子化 + 连续终端闭式 $t^{{n-2}}((1+t)^{{n-2}}-t^{{n-2}})$；$n\\le10$ 全类型 $420$ 例零负系数 | {BT}COMPUTATIONALLY_VERIFIED{BT}｜{BT}r1548a_cycles2.py{BT} |""",
      f"""| R1549-A | 幽灵边恒等式：$N=[(\\partial_xZ)(\\partial_yZ)-Z\\partial_x\\partial_yZ]_{{x=y=0}}$；R-路线 $N$ $=$ R1207-A/B 补偿不等式，$R=N-X^2$ 为严格强化 | {BT}PROVED{BT}-三行｜记号对齐 |""",
      f"""| R1550-A | EC-1：$M_N\\ge_{{\\rm coeff}}0\\Rightarrow M_R\\ge_{{\\rm coeff}}0$（$2048$ 边独立 $+50981$ 边队友，零反例）；坏边全在 $M_N$ 负域；$\\exists M_N\\ge0$ 边 $960/960$、$6500/6501$ | {BT}COMPUTATIONALLY_VERIFIED{BT}｜{BT}r1550a_ec1.py{BT}、{BT}r1543_edgechar.py{BT} |""",
    ]

def appB():
    return [
      f"""| D-212 | **EC-1 检验协议**：逐可用边算 $M_N,M_R$（移位 $M=(P-P_1-t^2P_2)/t$），判据「$M_R$ 含负系数 $\\Rightarrow$ $M_N$ 含负系数」；须同时核对恒等式 $M_R=M_N-2X_1X_2$（R1550-A） | 报"坏边但 $M_N\\ge0$"前先核对 $X_1X_2$ 项 |""",
      f"""| D-213 | **幽灵边恒等式把 R-路线并入 R1207 家族**：$N=[(\\partial_xZ)(\\partial_yZ)-Z\\partial_x\\partial_yZ]_{{x=y=0}}$，$X=Z_{{D_1}}-Z_{{D_2}}$；$R=N-X^2$ 的 $X^2$ 减除是**新的**、不在 R1207 内（R1549-A） | 禁止把 R1531–R1550 写成"独立新路线"；引用文献判据须落到 R1211/Kahn 家族 |""",
      f"""| D-214 | **环族 $R$ 的配对敏感**：同一间隔型在邻接/交叉配对下 $R$ 形态不同（邻接型完全因子化、交叉型 $t^2(2t+1)^k\\cdot$不可约正系数）；且 $R_{{C_n}}$ 与 $\\Delta_{{C_n}}$ 恰差顶端项 $-t^{{2n-4}}$（R1548-A） | 引用环族闭式须注明间隔型 + 配对型 |""",
      f"""| D-215 | **分层选边规则 L1–L5 只是经验判据**：$6501$ 图 $0$ 失败但纯度数型规则失败 $1$–$6$ 次（R1550-A、edge-char 报告） | 不得入证明链；只可作数值实验的选边启发式 |""",
    ]

def a5(line):
    return line.replace('R1531–R1542', 'R1531–R1550')

blocks = []
# 1) section 4.5 insert after R1547 review conclusion line
i1 = next(i for i,L in enumerate(lines) if L.startswith('**审稿结论（R1547 里程碑'))
ins1 = ['']+R1548(tot,per).split('\n')+['']+R1549().split('\n')+['']+R1550().split('\n')+['']+REVIEW().split('\n')
blocks.append((i1+1, ins1))
# 2) GAP-70 after GAP-69 row
i2 = next(i for i,L in enumerate(lines) if L.startswith('| GAP-69 |'))
blocks.append((i2+1, [gap70()]))
# 3) harms after H-aw row
i3 = next(i for i,L in enumerate(lines) if L.startswith('| **H-aw** |'))
blocks.append((i3+1, harms()))
# 4) ledger after R1547-B row
i4 = next(i for i,L in enumerate(lines) if L.startswith('| R1547-B |'))
blocks.append((i4+1, ledger()))
# 5) appendix B after D-211 row
i5 = next(i for i,L in enumerate(lines) if L.startswith('| D-211 |'))
blocks.append((i5+1, appB()))
# 6) index replace
for i,L in enumerate(lines):
    if '$(L)$ 计数与塌缩' in L and 'R1531–R1542' in L:
        lines[i] = a5(L); print('index updated at', i+1); break
else:
    print('WARN index not found')

# apply descending
for pos, ins in sorted(blocks, key=lambda x:-x[0]):
    lines[pos:pos] = ins
out = '\n'.join(lines)
# validations
ins_all = []
for pos, ins in blocks: ins_all += ins
odd = [s for s in ins_all if s.count('$')%2==1]
print('lines', len(lines), 'bytes', len(out.encode('utf-8')))
print('odd-dollar inserted lines:', len(odd))
for s in odd[:5]: print('ODD:', s[:150])
if odd: sys.exit(1)
# backup
bdir = os.path.join('logs','backups')
os.makedirs(bdir, exist_ok=True)
bak = os.path.join(bdir, '随机图去环数.md_pre_r1548_%s.md' % time.strftime('%Y%m%d_%H%M%S'))
shutil.copy2(path, bak)
print('backup', bak)
io.open(path,'w',encoding='utf-8',newline='').write(out)
print('written')
