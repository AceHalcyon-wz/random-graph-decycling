# -*- coding: utf-8 -*-
import io,os,shutil,sys,time
sys.stdout.reconfigure(encoding='utf-8')
P=r"D:/Users/15272/Desktop/AI4MATH/随机图去环数.md"
BT=chr(96)
shutil.copy2(P, r"D:/Users/15272/Desktop/AI4MATH/logs/backups/随机图去环数.md_pre_r1542_"+time.strftime("%Y%m%d_%H%M%S")+".md")
s=io.open(P,'r',encoding='utf-8',newline='').read()
L=s.split("\n")
assert s.count("§BT§")==0
def find1(sub, start=0):
    idx=[i for i,l in enumerate(L) if sub in l]
    assert len(idx)>=1, ("not found", sub)
    return idx
# --- fix R1541-A statement line
i=find1("R1541-A（$Z$-向量可加性引理")[0]
assert "**两端均非终端**的边" in L[i], L[i][:120]
L[i]=L[i].replace("**两端均非终端**的边 $e$","**任意边** $e$（含两端皆为终端的 $TT$ 边，按 $\\Pi_3\\hookrightarrow\\Pi_4$ 嵌入理解）")
# --- fix boundary sentence on next lines: find line with **边界**
j=find1("**边界**：$e$ 关联终端时**不成立**")[0]
k=L[j].find("**边界**：")
assert k>=0
newtail=("**边界（R1542-A 修正）**：可加性对**一切边**成立（R1542-A，$1313$ 图零失配）；真正的限制不是恒等式，而是 $R$-递推**只能用"
 "「至多一个终端端点」的边**——两端皆终端时收缩把两个终端标签并成一块，$R$ 泛函需要 $4$ 个互异终端、不可比（详见 R1542-A/B 与硬伤④）。"
 "｜§BT§research/r1541a.py§BT§、§BT§r1541g.py§BT§")
L[j]=L[j][:k]+newtail
# --- fix R1541 review conclusion 硬伤④
i=find1("**审稿结论（R1541 里程碑，增量）**")[0]
a=L[i].find("④ 可加性对终端关联边不成立")
assert a>=0
b=L[i].find("。", a)
assert b>a
repl=("④（R1542-A 修正）可加性对**一切边**成立，但 $R$-递推只能用「至多一个终端端点」的可用边；规范选边仍缺机制"
 "（R1542-E：$8$ 条度数型规则全部有反例，$\\min(\\deg u+\\deg v)$ 失败 $5$ 例）。")
L[i]=L[i][:a]+repl+L[i][b+1:]
# --- insert R1542 block after the R1541 review conclusion line
i=find1("**审稿结论（R1541 里程碑，增量）**")[0]
block=[
"",
"**R1542-A（广义 $Z$-向量可加性；§BT§PROVED§BT§ $+$ 数值零失配；修正 R1541-A 的边界表述）**：对**任意边** $e$（含两端皆为终端的 $TT$ 边），在 $\\Pi_3\\hookrightarrow\\Pi_4$ 嵌入意义下",
"$\\vec v(G)=\\vec v(G-e)+t\\,\\vec v(G/e)\\qquad(15\\ \\text{个}\\ Z_\\pi\\ \\text{分量逐一同式}).$",
"证明同 R1541-A：$F\\mapsto F/e$ 是保权双射（$|F/e|=|F|-1$）且收缩不改变任何终端对的连通性；$e$ 关联终端时收缩把两个终端标签并为一块，$\\vec v(G/e)$ 落在 $\\Pi_3\\hookrightarrow\\Pi_4$ 的子空间，等式按该嵌入逐分量成立。验证（$1313$ 图按边型分类）：$NT$-$NT$ $288/288$、恰一个终端端点 $3384/3384$、$TT$ $3857/3857$ **零失配** $\\Longrightarrow$ R1541-A 里「$e$ 关联终端时不成立」的表述**错误**，已就地修正。｜§BT§research/r1542a_additivity.py§BT§",
"",
"**R1542-B（停滞族消解 $+$ 好边普查；§BT§PROVED§BT§ 的可用边口径 $+$ §BT§COMPUTATIONALLY_VERIFIED§BT§）**：$R$-递推要求 $R(H/e)$ 可比，即 $e$ **至多一个终端端点**（称「可用边」）。对 R1541-D/E/F 的所谓停滞例逐条重算：$P_1$ 好边 $(1,4),(3,5)$；$P_2$ 另有 $(0,4)$；$P_3$ 好边 $(3,4),(1,5)$；$P_4$ 另有 $(0,5)$；$n=7$ 双非终端边例好边 $(2,4),(2,5),(0,6),(3,4),(1,6)$ $\\Longrightarrow$ **「停滞族」是「只许 $NT$-$NT$ 边」造成的假象**。普查（$n=5$ 全枚举 $1023$ 图，其中 $63$ 图无可用边；随机 $n=6$ $217$、$n=7$ $140$、$n=8$ $73$、$n=9$ $31$）：**NOGOOD $=0$、$R_{\\rm coeff}<0$ $=0$** $\\Longrightarrow$ 每个含可用边的图都有好边，且 $R$ 系数全非负。｜§BT§research/r1542b_goodedge.py§BT§、§BT§r1542c_census.py§BT§、§BT§r1542e_census.py§BT§",
"",
"**R1542-C（$R$ 的单项式基系数矩阵；§BT§PROVED§BT§）**：记 $ALL=(0,0,0,0)$、$P_{01\\vert23}=(0,0,1,1)$、$D_1=(0,1,0,1)$、$D_2=(0,1,1,0)$、$\\chi(a)=1[a=D_1]-1[a=D_2]$、$A=\\{0\\nsim1\\}$、$B=\\{2\\nsim3\\}$（各 $10$ 个划分）、$S_5:=Z_{BAD}=\\{0\\nsim1,2\\nsim3\\}\\setminus\\{D_1,D_2\\}$（$5$ 个）。则 $R=Q(\\vec v)$ 在对称基 $\\{Z_aZ_b\\}_{a\\le b}$ 上的系数为",
"$M_{aa}=1[a\\in A\\cap B]-1[a\\in S_5]-\\chi(a)^2,\\qquad M_{ab}=1[a\\in A]1[b\\in B]+1[b\\in A]1[a\\in B]-1[a\\in S_5]-1[b\\in S_5]-2\\chi(a)\\chi(b)\\ (a\\ne b),$",
"**负系数恰好 $10$ 个、每个 $-1$**：$(ALL,a)$ 与 $(P_{01\\vert23},a)$，$a\\in S_5$；其余全 $\\ge0$，对角全 $\\ge0$。验证 $90$ 图（$n=5,6,7$）四条恒等式（$N$、$X$、$R=N-X^2$、$R=\\sum M_{ab}Z_aZ_b$）**零失败**。｜§BT§research/r1542d_struct2.py§BT§",
"",
"**R1542-D（$R_{\\rm coeff}\\ge0$ 的单不等式化归；§BT§PROVED§BT§）**：由 R1542-C 立得",
"$R=\\sum_{M_{ab}>0}M_{ab}Z_aZ_b-\\sum_{a\\in S_5}Z_a\\,(Z+Z_{01\\vert23}),$",
"故 **$R$ 的 $t$-系数全非负 $\\iff$ 单条系数级不等式** $\\sum_{a\\in S_5}Z_a(Z+Z_{01\\vert23})\\le\\sum_{M_{ab}>0}M_{ab}Z_aZ_b$。这是 GAP-64 的最紧化归：右端是森林计数乘积的非负组合，左端只有 $10$ 个「全并/跨对并 $\\times$ 坏划分」交叉项。｜§BT§research/r1542d_struct2.py§BT§",
"",
"**R1542-E（规范选边的度数型规则全部失败；no-go）**：把「$\\min(\\deg u+\\deg v)$」等选边规则放到**可用边全集**上检验（$1376$ 个「有可用边且有至少一条好边」的图）：失败数 $\\min\\deg$ 和 **$5$**、$\\max\\deg$ 和 $23$、$\\min\\deg$ 和 $+$ 最大终端度 $4$、最大终端度优先 $18$、$\\max\\deg$(非终端端) $10$、$\\min\\deg$(非终端端) $4$、非终端端点终端邻居数 $\\max$/\\min$ $10$/$4$。反例（$n=5$，终端 $0..3$、非终端 $4$）：$E=\\{(0,3),(0,4),(1,3),(1,4),(2,3),(2,4)\\}$，可用边 $(0,4),(1,4),(2,4),(3,4)$，$\\min\\deg$ 和并列取 $(0,4)$ 为坏、唯一好边 $(2,4)$；另一例 $E=\\{(0,2),(0,4),(1,2),(1,4),(2,3),(3,4)\\}$ 唯一好边 $(3,4)$。$\\Longrightarrow$ **R1536-A 的「$60/60$」是采样偏差**；好/坏由终端标签在 $X$-对 $(0,1)/(2,3)$ 中的角色决定，度数不足以刻画，「规范选边」硬伤④仍 OPEN。｜§BT§research/r1542f_rules.py§BT§",
"",
"**审稿结论（R1542 里程碑）**：增量 $=$ ① **修正** R1541-A 的可加性边界（对一切边成立，但 $R$-递推只用可用边；R1542-A）；② **消解** R1541-D/E/F 的停滞族（R1542-B：可用边口径下 $0$ 个真停滞、普查 $0$ 反例）；③ **结构定理** R1542-C/D：$R$ 的系数矩阵只有 $10$ 个 $-1$ 负系数，$R_{\\rm coeff}\\ge0$ 化归为**单条系数不等式**。**学术档次**：二区骨架更硬（从「坏边分类」升到「精确系数矩阵 $+$ 单不等式 $+$ 好边零反例」）。**硬伤**：① 单不等式仍无纸面证明；② 一般权重版（GAP-66）未动；③ 规范选边被 R1542-E 否证（无度数型规则），「可用边中必有好边」仍只是计算事实；④ $R$ 路线与 P1a 主体仍只有 $(\\mathrm{L})$ 侧连接。**升档路径**：① 用 R1542-C 的 $10$ 个负项做符号反演（把 $Z_{01\\vert23}$、$Z$ 换成对应连通划分计数，看是否出现 Cauchy–Schwarz/正定核结构）；② 对 R1542-D 做单项式配对注入（每个坏交叉项匹配一个正项）。",
]
L=L[:i+1]+block+L[i+1:]
# --- H-aj / H-ak replacement
i=find1("| **H-aj** |")[0]
L[i]=("| **H-aj** | 补偿侧 R1540/R1541/R1542-A 结构性结果：$Z$-向量可加性对**一切边**成立（§BT§PROVED§BT§，R1542-A 修正 R1541-A 的边界表述，$1313$ 图零失配）、非终端叶/孤立点消去（§BT§PROVED§BT§）、度 $2$ 串联延拓（§BT§PROVED§BT§），故 $R$ 路线 $=$ 好边存在性 $+$ 停滞族基例，其余为二次型 $Q(\\vec v)$ 的代数；但 $R$-递推只能用「至多一个终端端点」的可用边 | 手稿应把三项递推/叶引理/度 $2$ 消去一次性作为二次型推论写出；「可加性对终端边不成立」**不得**再写（R1542-A 已修正）；规范选边仍缺（R1542-E 否证一切度数型规则，硬伤④未解） |")
i=find1("| **H-ak** |")[0]
L[i]=L[i][:-2]+("；**被 R1542-B 部分废止**：改用「至多一个终端端点」的可用边后，$P_1$–$P_4$ 与 $n=7$ 例全部有好边，故「停滞族」不是真障碍 | 该分类只能作「$NT$-$NT$ 边皆坏」的图类刻画，**不得**作归纳基例的必要族；手稿须按 R1542-B 的可用边口径重写 |")
# --- GAP-64 / GAP-65 replacement, new GAP-67
i=find1("| GAP-64 |")[0]
L[i]=("| GAP-64 | $R_{\\rm coeff}\\ge0$ 的删-缩归纳（$(L)$ 核心蓝图）：好边 $=$ $M_R\\ge_{\\rm coeff}0$ 的**可用边**（至多一个终端端点）；$R$ 路线内容 $=$ 好边存在性 $+$ 直接证明（停滞族已被 R1542-B 消解） | 蓝图 $+$ §BT§COMPUTATIONALLY_VERIFIED§BT§（$258/260$ 闭环、基例 $619/619$、坏边 $2/94$）；**R1533–R1542 进展**：四终端基例闭式（R1537，PROVED-identity）、三条精确消去律（R1541-A/B/C，PROVED）、可加性对一切边成立（R1542-A）、停滞族消解（R1542-B）、$R$ 的系数矩阵（R1542-C：负系数恰 $10$ 个 $-1$）与**单不等式化归**（R1542-D）；**下一动作**：证明单不等式（配对注入或正定核反演）$\\to$ 一般权重推广 |")
i=find1("| GAP-65 |")[0]
L[i]=("| GAP-65 | （**被 R1542-B 消解，降级为已解决**）「停滞图」是只许 $NT$-$NT$ 边的假象：放宽到可用边后 $P_1$–$P_4$、$n=7$ 例全有好边，普查 $1484$ 图 $0$ 反例 | §BT§COMPUTATIONALLY_VERIFIED§BT§；不再需要停滞族基例 | 新开放问题转 GAP-67 |")
i=find1("| GAP-66 |")[0]
L=L[:i+1]+["| GAP-67 | 好边存在性的证明（$(L)$ 归纳真正缺口）：可用边中必有好边（$1484$ 图零反例）；等价形式 $M_R(e)=2B(\\vec v(H-e),\\vec v(H/e))$ 与单不等式（R1542-D）；度数型选边规则全败（R1542-E） | OPEN；计算零反例、无纸面证明 | 下一动作：用 R1542-C 的 $10$ 个负项做 Cauchy–Schwarz/正定核反演，或对 R1542-D 做单项式配对注入 |"]+L[i+1:]
# --- new H rows
i=find1("| **H-al** |")[0]
newH=[
"| **H-am** | 补偿侧修正 R1542-A：$Z$-向量可加性对**一切边**（含 $TT$）在 $\\Pi_3\\hookrightarrow\\Pi_4$ 嵌入下成立（$NT$-$NT$ $288/288$、单终端 $3384/3384$、$TT$ $3857/3857$） | 手稿须删去「可加性对终端关联边不成立」；正确表述：$R$-递推只能用「至多一个终端端点」的可用边（$TT$ 收缩后仅 $3$ 个互异终端，$R$ 不可比） |",
"| **H-an** | 补偿侧 R1542-B：停滞族被消解（可用边口径下 $P_1$–$P_4$、$n=7$ 例全有好边），好边普查 $n=5$ 全枚举 $+$ 随机 $n=6..9$ 共 $1484$ 图 NOGOOD $0$、$R_{\\rm coeff}<0$ $0$ | 手稿不得把停滞族当归纳基例必要族；可写「好边存在性 $=$ 计算零反例 $+$ 无纸面证明」 |",
"| **H-ao** | 补偿侧 R1542-C/D：$R$ 的对称单项式基系数矩阵显式（负系数恰 $10$ 个 $-1$：$(ALL,a)$、$(P_{01\\vert23},a)$，$a\\in S_5$），故 $R_{\\rm coeff}\\ge0$ 化归为单条系数不等式 | 可作 $(L)$ 侧核心结构定理；但单不等式未证，且化归用的是 $Z_\\pi$ 全是森林计数这一非负性 |",
"| **H-ap** | 补偿侧 no-go R1542-E：$8$ 条度数型规范选边规则全有反例（$\\min(\\deg u+\\deg v)$ 失败 $5/1376$），R1536-A 的「$60/60$」是采样偏差 | 手稿不得使用任何「度数型选边」主张；硬伤④（规范选边）未解 |",
]
L=L[:i+1]+newH+L[i+1:]
# --- new D rows
i=find1("| D-195 |")[0]
newD=[
"| D-196 | **大文档绝不可用 read 工具输出回写**：read 对超大文件会截断（约 $36$K 字符/$381$ 行）；把拼接结果 write 回档曾把 $348819$ B 正文截成 $51136$ B（$381$ 行后全毁） | 大档改写只用 §BT§io.open(p,'r',newline='')§BT§ 读$\\to$改$\\to$§BT§io.open(p,'w',encoding='utf-8',newline='')§BT§ 写；改前 §BT§shutil.copy2§BT§ 到 §BT§logs/backups/§BT§；意外毁档时从 DSH 工作区捕获库 §BT§captures/§BT§ 取写入前快照恢复（本次快照 $0b3d6bf616ce1b7c9fe2e68d3519fa84fe3d2a05$） |",
"| D-197 | **「$60/60$」式规则成功率可能是采样偏差**：R1536-A 的 $\\min(\\deg u+\\deg v)$ 规则在可用边全集上失败 $5/1376$（R1542-E） | 规则类主张必须报失败例与数据集构造；不得只报成功率 |",
"| D-198 | **$Z_{BAD}$ 是 $5$ 个划分之和**（不只全分离 $s=(0,1,2,3)$）：$S_5=\\{(0,1,2,3),(0,1,0,2),(0,1,1,2),(0,1,2,0),(0,1,2,1)\\}$；$A=\\{0\\nsim1\\}$、$B=\\{2\\nsim3\\}$ 各 $10$ 个，$D_1=(0,1,0,1)$、$D_2=(0,1,1,0)$ | 用 $15$ 划分表时先按 $A/B/S_5$ 分类；不得把 $Z_{BAD}$ 写成单个划分 |",
"| D-199 | **$M_R(e)=2B(\\vec v(H-e),\\vec v(H/e))$**（$B$ 为 $Q$ 的双线性形式）：负贡献只来自 $10$ 个 $-1$ 交叉项，故好边判据可写成「正项和 vs $\\sum_{a\\in S_5}$」的系数比较 | 检查坏边时先算 $B$ 的两端分解，别直接展开 $R$ |",
"| D-200 | **停滞统计须用「可用边」口径**（至多一个终端端点）：只用 $NT$-$NT$ 边会把普通图误判为停滞（R1542-B） | 统计停滞前先枚举全部可用边并逐条算 $M_R$ |",
"| D-201 | **二次型对角系数不得重复扣减**：$a=b\\in S_5$ 时若走一般公式会扣两次 $1[a\\in S_5]$ | 对角须单列 $M_{aa}=1[a\\in A\\cap B]-1[a\\in S_5]-\\chi(a)^2$；矩阵实现先用 $15$ 划分恒等式自检 |",
]
L=L[:i+1]+newD+L[i+1:]
# --- ledger rows after R1541 row
i=find1("| R1541 | (A) Z-向量可加性")[0]
newR=[
"| R1542-A | 广义 $Z$-向量可加性（$\\SBT$PROVED$\\SBT$）：对**一切边**（含 $TT$）$\\vec v(G)=\\vec v(G-e)+t\\vec v(G/e)$ 在 $\\Pi_3\\hookrightarrow\\Pi_4$ 嵌入下成立；$NT$-$NT$ $288/288$、单终端 $3384/3384$、$TT$ $3857/3857$ 零失配；修正 R1541-A 边界表述 | $\\SBT$PROVED$\\SBT$｜$\\SBT$research/r1542a_additivity.py$\\SBT$ |",
"| R1542-B | 停滞族消解 $+$ 好边普查：$P_1$–$P_4$、$n=7$ 例按可用边口径全有好边；$n=5$ 全枚举 $1023$ $+$ 随机 $n=6..9$ $461$ 图 NOGOOD $0$、$R_{\\rm coeff}<0$ $0$ | $\\SBT$COMPUTATIONALLY_VERIFIED$\\SBT$｜$\\SBT$research/r1542b_goodedge.py$\\SBT$、$\\SBT$r1542c_census.py$\\SBT$、$\\SBT$r1542e_census.py$\\SBT$ |",
"| R1542-C | $R$ 的单项式基系数矩阵（$\\SBT$PROVED$\\SBT$）：负系数恰 $10$ 个 $-1$（$(ALL,a)$、$(P_{01\\vert23},a)$，$a\\in S_5$）；$N$、$X$、$R=N-X^2$、$R=\\sum M_{ab}Z_aZ_b$ 四式 $90$ 图零失败 | $\\SBT$PROVED$\\SBT$｜$\\SBT$research/r1542d_struct2.py$\\SBT$ |",
"| R1542-D | 单不等式化归（$\\SBT$PROVED$\\SBT$）：$R_{\\rm coeff}\\ge0$ $\\iff$ $\\sum_{a\\in S_5}Z_a(Z+Z_{01\\vert23})\\le\\sum_{M_{ab}>0}M_{ab}Z_aZ_b$ | $\\SBT$PROVED$\\SBT$｜$\\SBT$research/r1542d_struct2.py$\\SBT$ |",
"| R1542-E | 规范选边 no-go：$1376$ 图数据集上 $8$ 条度数型规则全有反例（$\\min(\\deg u+\\deg v)$ 失败 $5$）；反例 $n=5$ $E=\\{(0,3),(0,4),(1,3),(1,4),(2,3),(2,4)\\}$ 唯一好边 $(2,4)$；R1536-A 的 $60/60$ 是采样偏差 | no-go｜$\\SBT$research/r1542f_rules.py$\\SBT$ |",
]
L=L[:i+1]+newR+L[i+1:]
# --- A.5 index update
i=find1("| $(L)$ 计数与塌缩 |")[0]
L[i]=L[i].replace("R1531–R1541","R1531–R1542")
out="\n".join(L).replace("\\SBT","§BT§").replace("§BT§",BT)
assert "§BT§" not in out
assert out.count(BT)==out.count(BT)
io.open(P,'w',encoding='utf-8',newline='').write(out)
print("written lines",len(out.split("\n")),"bytes",len(out.encode('utf-8')))
# verify
L2=out.split("\n")
bad=[]
for n,l in enumerate(L2,1):
    if l.count("$")%2!=0: bad.append((n,l[:80]))
print("unbalanced $ lines:",len(bad)); [print(b) for b in bad[:10]]
print("backslashes-backtick:",out.count(chr(92)+BT))
