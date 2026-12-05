# -*- coding: utf-8 -*-
import io
BT = chr(96)
BS = chr(92)
p = "随机图去环数.md"
s = io.open(p, encoding="utf-8").read()

leak = s.count(BS + BT)
s = s.replace(BS + BT, BT)
s = s.replace("$+" + BS + "$", "$+$")
s = s.replace(BS + "textbf{不是}", BS + "text{不是}")
print("leaked bs-bt:", leak, "-> now", s.count(BS + BT), "| bs-dollar:", s.count(BS + "$"))

AE = """@@| R1533 | 坏边系统统计：非终端边 $423$ 条中好边 $422$、坏边 $1$、不整除 $0$、停滞 $0$；唯一坏边 $n=9,m=12,e=(6,7)$，$M_R=[0,0,0,1,13,74,240,479,583,382,60,-72,-32]$（负系数仅最高两阶） | §BT§COMPUTATIONALLY_VERIFIED§BT§ | §BT§research/r1533a_bad.py§BT§ |
| R1534 | 结构化搜索 $60$ 图 anybad $0$ stall $0$；基例因式分解 $R=2t^2(26t^3+26t^2+9t+1)$（$K_4+3$ 点，$X\\equiv0$）、$2t^2(50t^3+42t^2+12t+1)$（$K_4+4$ 点）、$t^3(2t+1)(4t+1)(8t^2+7t+2)$（$n=6$） | §BT§COMPUTATIONALLY_VERIFIED§BT§ | §BT§research/r1534a_structured.py§BT§ |
| R1535 | 终端-非终端恒等式 $160/160$；扩展验证器 $120$ 图闭环、基例 $862/862$；第二实现基例 $1617/1617$ 零坏、$160$ 图闭环；可选边 $465$ 中坏 $9$（$n=8,m=11,e=(0,5)$：$M_R=[0,0,0,1,12,61,160,199,14,-241,-198]$） | §BT§COMPUTATIONALLY_VERIFIED§BT§ | §BT§research/r1535a_extended.py§BT§、§BT§r1535b_base.py§BT§ |
| R1536 | 选边规则成功率：$\\min(\\deg u+\\deg v)$ $60/60$、优先终端边 $58/60$、负度和 $55/60$、$\\max$ $55/60$；重数族（$K_4+$对边，$k\\le4$）恒 $R=[0,0,2,4,0]$；重数 $\\le3$、$m\\le12$ 基例 $3676$ 例零负 | §BT§COMPUTATIONALLY_VERIFIED§BT§ | §BT§research/r1536b_base_rules.py§BT§ |
| R1537 | (a) 四终端基例族闭式（§BT§PROVED-identity§BT§）：$X=W_{ua}W_{vb}-W_{ub}W_{va}$，$R=W_{ua}W_{vb}(1+W_{ua}+W_{vb})+W_{ub}W_{va}(1+W_{ub}+W_{va})$（六单项式全正；$s_0=W_{uv},s_5=W_{ab}$ 不出现）；(b) 闭式仅对四互异终端成立（退化终端 $78/222$ 失配）；(c) 多元系数全非负为假（$K_5$ $4/138$ 负） | §BT§PROVED-identity§BT§ + §BT§COMPUTATIONALLY_VERIFIED§BT§ + no-go | §BT§research/r1537a_basepoly.py§BT§、§BT§r1537c_multivar_stress.py§BT§、§BT§r1537d_baseformula.py§BT§ |
| R1538 | 四终端基例 $40/40$ 与闭式一致（$Z_{D_1}=W_{ua}W_{vb}$、$Z_{D_2}=W_{ub}W_{va}$）；非终端叶 $12/12$：$R(H)=(1+t)^2R(H-z)$、$M_R=2R(H-z)$；度 $2$ 非终端点 $10/10$ 给 $Q\\ge0$（$t=2$ 样本 $[384,0,112,0,42,824,0,232,940,0]$） | §BT§COMPUTATIONALLY_VERIFIED§BT§ | §BT§research/r1538a_leafdeg2.py§BT§ |
| R1540 | 移位勘误：正确移位 $M(P)=(P(H)-P(H-e)-t^2P(H/e))/t$；正确移位下 $M_N=M_R+2X(H-e)X(H/e)$ 逐系数 $0$ 失配，故文档 R1531-A 公式正确、早前"勘误"撤回 | §BT§PROVED-identity§BT§ | §BT§research/r1540a_MN.py§BT§ |
| R1541 | (A) Z-向量可加性（PROVED）：$e$ 两端非终端 $\\Rightarrow \\vec v(G)=\\vec v(G-e)+t\\vec v(G/e)$，$43/43$（$R=Q(\\vec v)$ 二次型、rank $5$、signature $(2,3)$）故三项递推是二次型代数；(B) 非终端叶/孤立点消去（PROVED）：$\\vec v=(1+t)\\vec v(H-z)$ / $\\vec v(H-z)$，故停滞图无非终端叶；(C) 串联延拓（PROVED）：$\\vec v(H)=(1+2t)\\vec v_0+t^2\\vec v(H_0^{x\\sim y})$，$39/39$；(D) 停滞普查：$n\\le6,m\\le9$ 全枚举 $23517$ 图得 $120$ 停滞，$R$ 唯一 $=2t^4(1+t)^2(2t+1)$；(E) 单非终端边族 $996$ 轨道 / $153$ 个 $R$ / 坏轨道 $4$（$|A|,|B|\\ge2$、$T=\\{(0,1),(0,2)\\}$，显式 $P_1$–$P_4$）；(F) 扇扩展 $40/64$ 仍停滞且 $R$ 有全正因子式、$n=7$ 双非终端边停滞例 | §BT§PROVED§BT§ + §BT§COMPUTATIONALLY_VERIFIED§BT§ | §BT§research/r1541a.py§BT§、§BT§r1541d_stallclass.py§BT§、§BT§r1541e.py§BT§、§BT§r1541g.py§BT§、§BT§r1541g_stalls.json§BT§ |
"""

DD = """@@| D-190 | **删-缩移位约定**：$M(P):=(P(H)-P(H-e)-t^2P(H/e))/t$；误写 $(P(H)-tP(H-e)-t^2P(H/e))/t$ 会破坏 $M_N=M_R+2X_0X_1$ 并伪造"文档 $M_R$ 公式错误"（R1540-A） | 任何 $M$ 结构检验先跑锚点 $H=C_4$（$N=2t^2(2t+1)$）与 $M_N-M_R-2X_0X_1\\equiv0$ 自检 |
| D-191 | **划分枚举（restricted growth strings）的上界循环**：新块取值须用 range(mx+2)；用 range(mx+1) 且 mx 初值 $-1$ 会返回空列表，使检验空转（R1541-A 首版） | 枚举器先断言每个 $n$ 的划分数等于 Bell 数再使用 |
| D-192 | **串联延拓引理的 $t$ 因子**：度 $1$ 项为 $2t\\,v_0$（不是 $2v_0$）。测试式漏 $t$ 会得到 $44/44$、$51/51$ 的伪失配 | 按 $z$ 的度数拆块（zdeg0/zdeg1/zdeg2）与公式逐块比对：zdeg0$=v_0$、zdeg1$=2t\\,v_0$、zdeg2$=t^2v_{\\rm id}$ |
| D-193 | **$M_R$ 公式无需勘误**：$M_R=M_N-2X(H-e)X(H/e)$ 与 $M_N=M_R+2X_1X_2$ 是同一式，正确移位下 $0$ 失配（R1540-A） | 不得把该式写成"待勘误"；若出现失配先查移位（D-190） |
| D-194 | **「停滞 $\\Rightarrow$ 唯一非终端边」为假**：$n=7,m=9$ 有两条非终端边的停滞图（$R=[0,0,0,0,0,2,10,18,14,4]$，R1541-F） | 停滞刻画只能写「非终端子图极小」（无叶、无孤立非终端点、无度 $2$ 串联可约点） |
| D-195 | **停滞族统计前须剥叶**：唯一非终端边是"非终端叶边"时按 R1541-B 的 $\\vec v=(1+t)\\vec v(H-z)$ 可消去，故不算真停滞；扇形扩展中 $|C|=1$ 的附着点即属此类 | 统计停滞族时先迭代剥除非终端叶与非终端孤立点，再判"全非终端边皆坏" |
"""

HH = """@@| **H-ai** | 补偿侧 $R$-路线批次 R1533–R1538：坏边 $1/423$、基例 $1617/1617$、四终端闭式 $R=W_{ua}W_{vb}(1+W_{ua}+W_{vb})+W_{ub}W_{va}(1+W_{ub}+W_{va})$（§BT§PROVED-identity§BT§）、选边启发式 $\\min(\\deg u+\\deg v)$ $60/60$、多元系数非负 no-go | 手稿可把四终端基例族写成闭式引理（终端非退化型全覆盖）；不得把闭式外推到退化终端（$78/222$ 失配）；"多元全系数非负"只能作 no-go |
| **H-aj** | 补偿侧 R1540/R1541 结构性结果：$Z$-向量可加性（PROVED）、非终端叶/孤立点消去（PROVED）、度 $2$ 串联延拓（PROVED），故 $R$ 路线 $=$ 好边存在性 $+$ 停滞族基例，其余为二次型 $Q(\\vec v)$ 的代数 | 手稿应把三项递推/叶引理/度 $2$ 消去一次性作为二次型推论写出，只留两个独立命题；但可加性对终端关联边不成立，规范选边仍缺（硬伤④未解） |
| **H-ak** | 补偿侧停滞族分类 R1541-D/E/F：$n\\le6,m\\le9$ 全枚举 $120$ 例 $R$ 唯一 $=2t^4(1+t)^2(2t+1)$；单非终端边族 $996$ 轨道仅 $4$ 坏轨道（$P_1$–$P_4$，$T=\\{(0,1),(0,2)\\}$、$|A|,|B|\\ge2$）；扇扩展 $40/64$ 仍停滞且有全正因子式 | 可作显式基例族证书；不得写「停滞 $\\Rightarrow$ 唯一非终端边」（$n=7$ 反例）；$n\\ge7$ 分类仍 OPEN |
| **H-al** | 补偿侧 no-go R1537-C：$R$ 的多元边权展开系数非负为假（$K_5$ $4/138$、$K_4+$点 $12/414$、随机图 $26/717$ 等） | 不得把"多元全系数非负/全正"当作 $R\\ge0$ 或 $(L)$ 的证明路线；uniform 权闭式不受影响 |
"""

GAPNEW = """@@| GAP-65 | 停滞图（全非终端边皆坏）的结构分类与基例证明：$n\\le6,m\\le9$ 全枚举 $120$ 例均为单非终端边族且 $R=2t^4(1+t)^2(2t+1)$；单非终端边族 $996$ 轨道中坏轨道 $4$（$P_1$–$P_4$：$T=\\{(0,1),(0,2)\\}$、两侧 $|A|,|B|\\ge2$）；扇扩展 $40/64$ 仍停滞；已有 $n=7$ 双非终端边停滞例 | §BT§COMPUTATIONALLY_VERIFIED§BT§（$n\\le9$ 抽样）；无纸面证明 | 下一动作：写成「非终端子图极小树 + 共享顶点二边 + 两侧 $\\ge2$ 挂接」的显式基例证书，并证明其 $R$ 的乘积型全正因子式 |
| GAP-66 | $R$-路线的一般权重版：$e$ 两端非终端时 $\\vec v(G)=\\vec v(G-e)+w_e\\vec v(G/e)$ 仍真，但加权 $M$ 与「好边」判据需重推（平行/重边、$w_{xy}$ 权重因子） | OPEN；uniform 权口径已闭 | 下一动作：先推 $w_e$ 可加性下的 $M_N=M_R+2X_1X_2$ 加权版，再检验 $K_4$ 对边族的加权坏边判据 |
"""

L = s.split("\n")
def insert_after(anchor, block, name):
    idx = [i for i,l in enumerate(L) if l.startswith(anchor)]
    assert len(idx) == 1, (name, idx)
    L.insert(idx[0]+1, block.lstrip("@@").rstrip("\n"))

insert_after("| R1522 || R1522 |", AE, "appendixA")
insert_after("| D-189 |", DD, "appendixB")
insert_after("| **H-ad** |", HH, "hardtable")
s = "\n".join(L)

old64 = "**下一动作**：坏边结构刻画 $\\to$ 停滞族基例 $\\to$ 一般权重推广"
print("gap64 count:", s.count(old64))
if s.count(old64) == 1:
    new64 = "**R1533–R1541 进展**：坏边统计 $422/423$（R1533）、四终端基例闭式（R1537，PROVED-identity）、三条精确消去律（R1541-A/B/C，PROVED）、停滞族 $n\\le6$ 单非终端边完全分类（R1541-D/E：$R=2t^4(1+t)^2(2t+1)$，$996$ 轨道仅 $4$ 坏轨道 $P_1$–$P_4$）；**下一动作**：停滞族纸面基例（含 $n\\ge7$ 双非终端边型）$\\to$ 一般权重推广"
    s = s.replace(old64, new64)

L2 = s.split("\n")
idx = [i for i,l in enumerate(L2) if l.startswith("| GAP-64 |")]
assert len(idx) == 1
L2.insert(idx[0]+1, GAPNEW.lstrip("@@").rstrip("\n"))
s = "\n".join(L2)

s = s.replace("§BT§", BT)
oldrow = "R1309, R1313 |"
print("A.5 anchor count:", s.count(oldrow))
if s.count(oldrow) == 1:
    s = s.replace(oldrow, "R1309, R1313, R1531–R1541 |")

assert "§BT§" not in s and "@@" not in s
io.open(p, "w", encoding="utf-8", newline="\n").write(s)
print("lines now:", s.count("\n")+1)
