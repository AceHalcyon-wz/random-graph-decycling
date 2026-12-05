# -*- coding: utf-8 -*-
"""R2441 文档更新: §0.0 原位替换, 追加 R2441-A, §10.5 队首, §11.3 D-376, §11.6 审查.
原子写: 先备份, 再单次写入, 写后断言."""
import io
import os
import shutil
import hashlib

DOC = r"d:\Users\15272\Desktop\AI4MATH\随机图去环数.md"
BAK = r"d:\Users\15272\Desktop\AI4MATH\logs\backups\decycling_20261121_pre-R2441.md"

src = io.open(DOC, "r", encoding="utf-8", newline="").read()
n0_lines = src.count("\n") + (0 if src.endswith("\n") else 1)
b0 = len(src.encode("utf-8"))
h0 = hashlib.sha256(src.encode("utf-8")).hexdigest()
os.makedirs(os.path.dirname(BAK), exist_ok=True)
shutil.copy2(DOC, BAK)
assert os.path.exists(BAK)

# ---------- 1. §0.0 原位替换 ----------
old_s00 = """exact=最新 R = R2434-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\\mathcal K$ 仍 CONDITIONAL。
exact=主靶：加边单调性 (M) $T_{\\rm c}(H+g)\\succeq_{\\rm coeff}T_{\\rm c}(H)$——由 R2440-A(i)(ii) 它蕴含 $\\mathcal K$，且只需在 2-核上证（悬挂叶给精确因子 $(1+t)^2$）；与 $\\delta_{\\rm H}=o(n/\\log n)$ 并列；门已覆盖 16042 例零负。$(U)$ 侧为 GAP-4／GAP-2。
exact=已证／已否：极小见证四族分类与锐下界（R2430-A）加本轮上界（圈计数集中加条件化路装配加嵌套两矩），$s_{\\min}$ 两侧合拢；R2189-A 的 $s_0$ 口径仍只是 $s_{\\min}$ 的下界。
exact=机检边界：$n\\le6$ 全标号连通图穷举 1082 见证、$\\ell=4..7$ 暴力普查、34336 图口径恒等式、$c=3,4,6,10$ 乘 $n=10^4..10^{12}$ Markov 界；本轮新增 $n\\in\\{400,900,2000,4000\\}$ 乘 $c\\in\\{2,3,4\\}$ 的圈／完成两矩门与 $n\\le12$ 的 30 例 $h$-公式门。
exact=下一动作：① 在 $n\\le30$ 精确谱上定标 $u_\\ell$ 的位移分布（近 1 根的 $\\vert\\epsilon_\\ell\\vert$ 是否为 $\\Theta(1)$），据此判根位移证书的存在性；② 给 $\\prod_\\ell(1-u_\\ell)$ 的逐根 Gram／判别式表示或形式化 no-go；③ 用四族路装配把私有见证注入的像计数化，攻 $\\delta_{\\rm H}\\le C$；④ 给 $\\Pr_p[\\mathrm{pf}]$ 在 ER 上的率，闭合 $\\mathcal U_n$ 饱和；⑤ 构造 GAP-99 的顶点数插值耦合。
exact=文档统计：见 R2431-A 块末 $(\\Delta\\text{行},\\Delta B)$。"""

new_s00 = """exact=最新 R = R2441-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\\mathcal K$ 仍 CONDITIONAL。
exact=主靶：两副本交叉项 (DC) $B=z(G-e)^{\\top}\\Phi z(G/e)\\succeq_{\\rm coeff}0$——由 R2441-A(ii) 的 $T_{\\rm c}(G)-T_{\\rm c}(G-e)=tB+t^2T_{\\rm c}(G/e)$ 与 (M) 精确同一化，并由 R2440-A(i) 推出 $\\mathcal K$；(M) 相对 (DC) 的唯一松弛是 $t^2T_{\\rm c}(G/e)$，而 7512 例门内 $B\\succeq0$ 零违例，故 (M) 不比 (DC) 更窄。与 $\\delta_{\\rm H}=o(n/\\log n)$ 并列；$(U)$ 侧为 GAP-4／GAP-2。
exact=已证／已否：R2441-A 给合并向量=收缩向量（$Y=z(H/g)$）、极化展开 $u^{\\top}\\Phi v=(u_a+u_c)(v_b+v_c)+(u_b+u_c)(v_a+v_c)+u_n(v_c-v_e)+v_n(u_c-u_e)$、桥边退化 $B=2Q(G-e)$；(DC) 的可攻形态为 $T_{\\rm c}(G)\\succeq T_{\\rm c}(G-e)+t^2T_{\\rm c}(G/e)$ 与上述双线性比较（两副本 $K$）。
exact=机检边界：$n\\le4$ 全标号图乘全部非边、$n=5..9$ 随机、$K_4..K_6$ 及其去边、$K_{3,3},K_{3,4},Q_3,W_5$、Petersen、$C_5$、$C_6+3$ 弦、$\\theta_{222}$、哑铃，共 7512 个 $(G,e)$ 或 $(H,g)$ 实例：$B$、$Q(G/e)$、$\\Delta T$ 逐系数零负；删除—收缩恒等式 1190/1190 残差 0。
exact=下一动作：① 证 (DC) 的两副本比较（唯一剩余交叉项靶，等价于顶点劈裂单调）；② 在 $n\\le30$ 精确谱上定标 $u_\\ell$ 位移分布；③ 用四族路装配把私有见证注入的像计数化，攻 $\\delta_{\\rm H}\\le C$；④ 给 $\\Pr_p[\\mathrm{pf}]$ 在 ER 上的率，闭合 $\\mathcal U_n$ 饱和；⑤ 构造 GAP-99 顶点数插值耦合。
exact=文档统计：见 R2441-A 块末 $(\\Delta\\text{行},\\Delta B)$。"""
assert src.count(old_s00) == 1
src = src.replace(old_s00, new_s00, 1)

# ---------- 2. 追加 R2441-A ----------
anchor_r2440 = "exact=$(\\Delta\\text{行},\\Delta B)=(+10,+2110)$"
assert src.count(anchor_r2440) == 1

R2441 = r"""[R2441-A]
object=加边增量的收缩同一化、(DC) 的极化展开与 (M) 等价性校准；状态 PROVED 加 COMPUTATIONALLY_VERIFIED 加 GAP
exact=(i) 对象与定义域：有限简单图 $H$、三终端 $u,v,w$ 互异、非边 $g=xy$；五类 $z=(n,a,b,c,e)$（$n$ 全分离、$a$ 仅 $u\sim v$、$b$ 仅 $v\sim w$、$c$ 仅 $u\sim w$、$e$ 全连通）；$Q(z)=ab+ac+bc+c^2+cn-ne=T_{\rm c}$（双引擎：$Z_{u\nsim v}Z_{v\nsim w}-Z_1Z$ 与 $Q$，1216 实例零失配）；$H/g$ 为多重图收缩（平行边保多重数、去自环、终端标号随像）。定义域为 P1a 定义域（§0.4(d)）。
exact=(ii) 合并向量=收缩向量（PROVED-双射）：$Y_P=\sum_{F\ \text{森林},\ x\nsim y}t^{\vert F\vert}\mathbf 1[cl(F+g)=P]$ 逐分量等于 $z_P(H/g)$；证为"含 $g$ 的森林 $\leftrightarrow$ 收缩图森林"标准双射加"收缩不改变三终端连通型"。故 $z(H+g)=z(H)+t\,z(H/g)$，$T_{\rm c}(H+g)-T_{\rm c}(H)=tB+t^2T_{\rm c}(H/g)$，$B=z(H)^{\top}\Phi z(H/g)$。门：6322 例该恒等式残差 0（直接合并引擎对撞 $Q(z+tw)$ 引擎）。
exact=(iii) 极化展开（PROVED，sympy 残差 0）：对任意两个五类向量 $u,v$，$u^{\top}\Phi v=(u_a+u_c)(v_b+v_c)+(u_b+u_c)(v_a+v_c)+u_n(v_c-v_e)+v_n(u_c-u_e)$；故交叉项只含两个乘积（系数级非负）与两个 $T_{\rm c}$ 型差，负性只能来自 $u_n(v_e-v_c)$ 与 $v_n(u_e-u_c)$。
exact=(iv) 等价性链与校准（PROVED-逻辑）：(DC)$[B\succeq_{\rm coeff}0\ \forall(G,e)]\Longrightarrow(M)\Longrightarrow\mathcal K$（第一箭头用 $T_{\rm c}(G/e)\succeq0$ 即更少顶点上的 $\mathcal K$ 加 (ii)，第二箭头 R2440-A(i)）；反向不成立——由 (M) 只能读 $B\succeq-t\,T_{\rm c}(G/e)$。故 (M) 的全部额外松弛恰是 "$t^2T_{\rm c}(G/g)$ 的抵消"，而 7512 例门内该松弛从未被使用（$B\succeq0$ 零违例），(M) 与 (DC) 在证据面内不可区分；R2440-A 的" (M) 比 $\mathcal K$ 窄"应读作"窄在 $t^2$ 项"，不构成新的可攻性。
exact=(v) 两种等价可攻形态（PROVED-等价）：(DC)$\iff T_{\rm c}(G)\succeq T_{\rm c}(G-e)+t^2T_{\rm c}(G/e)$（加强单调性，即顶点劈裂不降低 $T_{\rm c}$）；$\iff u_n(v_e-v_c)+v_n(u_e-u_c)\preceq(u_a+u_c)(v_b+v_c)+(u_b+u_c)(v_a+v_c)$（两副本 $K$），其中 $(u,v)=(z(G-e),z(G/e))$。这是 $K:n(e-c)\preceq(a+c)(b+c)$ 的双线性化：单副本注入族（R2370-A／R2372-A／R2373-A／R2374-A 的常数 2 界）原理上只证单副本形，不能闭合本式。
exact=(vi) 桥边退化（PROVED）：$e$ 为桥时 $z(G/e)=z(G-e)$，$B=2Q(G-e)\succeq0$，故 (DC) 在桥上由 $\mathcal K$ 推出，回收 R1204-A 的桥引理；故 (DC) 是 $\mathcal K$ 的真推广而非坐标伪影。
exact=(vii) 门（COMPUTATIONALLY_VERIFIED）：7512 个实例（$n\le4$ 全部标号图乘全部非边乘全部有序三元组、$n=5,6,7$ 随机乘 6–10 个三元组、加 $K_4,K_4-e,K_5,K_5-e,K_6,K_6-e,K_{3,3},K_{3,4},Q_3,W_5$、Petersen、$C_5$、$C_6+3$ 弦、$\theta_{222}$、哑铃乘随机三元组；$m\le18$）：$B$、$Q(G/e)$、$\Delta T$ 逐系数零负；删除—收缩恒等式 1190/1190 残差 0；退化（收缩合并两终端、五类语义失效）205 例单列不计。脚本 research/r2441/monotone_split.py、dc_probe.py、sym_check.py 与 decycling_results/finiten/r2441_monotone_split.json、r2441_dc_probe.json。
exact=(viii) 适用与残余：全部为有限图恒等式加有限门；$B\succeq0$（即 (DC)/CP）未证，故 $\mathcal K$、$(L)$、P1a 未证；$[t^0]B\equiv0$ 与顶壳塌缩与 R2165-A 一致；多重图收缩必须保平行边重数与终端像（D-376），否则恒等式与 $B$ 符号均出现伪违例（首轮 927/1190 伪失配、4 例伪 (DC) 反例）。
exact=$(\Delta\text{行},\Delta B)=(+%d,+%d)$"""

src = src.replace(anchor_r2440, anchor_r2440 + "\n" + R2441 % (0, 0), 1)

# ---------- 3. §10.5 队首 ----------
anchor_q = "exact=队首（R2440-A 后）："
i = src.find(anchor_q)
assert i >= 0 and src.count(anchor_q) == 1
j = src.find("\n", i)
old_q = src[i:j]
new_q = ("exact=队首（R2441-A 后）：① 证 (DC) $B=z(G-e)^{\\top}\\Phi z(G/e)\\succeq_{\\rm coeff}0$，"
         "用 (v) 的两副本比较 $u_n(v_e-v_c)+v_n(u_e-u_c)\\preceq(u_a+u_c)(v_b+v_c)+(u_b+u_c)(v_a+v_c)$；"
         "它与 (M) 在 7512 例门上不可区分（R2441-A(iv)），故不再把 (M) 当更窄的靶；"
         "禁止再走 coalescent 五类转移的逐项非负（(iii) 给的两个乘积项之外仍有 $T_{\\rm c}$ 型差）；"
         "② 算 $\\Delta_{\\rm top}(7)$；③ 证 $\\delta_{\\rm H}=o(n/\\log n)$；④ GAP-4／GAP-2；⑤ 三个未构造构件。"
         "禁止再用 $h$-向量非负性、单负块、ULC、低阶幂和加纯约束族、固定划分跨边单调性、"
         "以及把 R2189-A 的 $s_0$ 当 $s_{\\min}$ 定标（R2428-A(vii)(ix)(x)、R2429-A(v)、R2430-A(vii)）。")
src = src[:i] + new_q + src[j:]

# ---------- 4. §11.3 D-376 ----------
anchor_d375 = "exact=D-375（R2425-A）：Abel 求和"
i = src.find(anchor_d375)
assert i >= 0 and src.count(anchor_d375) == 1
j = src.find("\n", i)
D376 = ("\nexact=D-376（R2441-A）：收缩类恒等式 $z(G)=z(G-e)+tz(G/e)$ 的两个实现前提——"
        "(a) $G/e$ 的平行边必须保多重数（森林至多取一条平行边，去重会使 $Z$ 与五类计数整体偏小）；"
        "(b) 终端标号必须随收缩像显式跟踪（五类语义只对三终端互异成立，合并两终端的实例须单列）。"
        "违反 (a) 的症状是删除—收缩恒等式大面积伪失配（首轮 927/1190）与 4 个伪 (DC) 反例，"
        "违反 (b) 的症状是 $Q(G/e)$ 与该图真实 $T_{\\rm c}$ 不符；两者都不是数学反例。")
src = src[:j] + D376 + src[j:]

# ---------- 5. §11.6 审查 ----------
anchor_h = "exact=档次：中科院二区偏上的严格 whp 结构定理（见证尺度的两矩合拢）"
i = src.find(anchor_h)
assert i >= 0 and src.count(anchor_h) == 1
j = src.find("\n", i)
REV = ("\nexact=档次：中科院二区偏上，价值在把 (M) 与 (DC) 精确同一化、给交叉项一个可计算的双线性展开，"
       "并把 P1a 的森林侧入口收敛为单条两副本不等式；不证明 $\mathcal K$／$(L)$／P1a。"
       "硬伤：H1 (ii) 的双射是标准删除—收缩加连通型不变，属定义级，优先权让出；"
       "增量只能表述为 (iii) 的极化展开、(iv) 的校准、(v) 的等价形态与 (vi) 的桥边退化。"
       "H2 (iv) 的\"不可区分\"是 7512 例有限门上的证据陈述，不是定理；(M) 与 (DC) 的逻辑强弱差是 $t^2T_{\\rm c}(G/e)$，"
       "未被任何门激活，禁止读作两者等价。"
       "H3 (v) 的\"单副本注入族原理上不能闭合\"是范围判定，不是不可能定理——带标记余域或多边搬移不在该族内。"
       "H4 门为单实现加独立引擎对撞（直接合并对撞 $Q(z+tw)$、$2^m$ 全子集并查集、sympy 符号残差），"
       "判别力由 205 例退化单列与 D-376 两处伪反例的复现—清除承担。"
       "H5 未触及 $(U)$ 侧、Bethe 层 $o(n)$ 相消与真实 BP 不动点。"
       "升档：把 (v) 的两副本比较写成带标记双射（两副本各自带边集标记），或用 R2174-A 的 2-和转移对顶点劈裂逐类分解。")
src = src[:j] + REV + src[j:]

# ---------- 落盘 + 差分 ----------
b1 = len(src.encode("utf-8"))
n1_lines = src.count("\n") + (0 if src.endswith("\n") else 1)
dl, db = n1_lines - n0_lines, b1 - b0
src = src.replace("exact=$(\\Delta\\text{行},\\Delta B)=(+0,+0)$",
                  "exact=$(\\Delta\\text{行},\\Delta B)=(+%d,+%d)$" % (dl, db), 1)
b1 = len(src.encode("utf-8"))
with io.open(DOC, "w", encoding="utf-8", newline="\n") as f:
    f.write(src)

# ---------- 写后四查 ----------
txt = io.open(DOC, "r", encoding="utf-8", newline="").read()
assert "\r" not in txt and "\t" not in txt
assert "\u007c" not in txt.replace("\\vert", "")
assert txt.count("$") % 2 == 0
print("lines:", txt.count("\n") + (0 if txt.endswith("\n") else 1), "delta_lines:", dl)
print("bytes:", len(txt.encode("utf-8")), "delta_bytes:", db)
print("dollar parity:", txt.count("$") % 2)
print("pipes(raw U+007C):", txt.count("\u007c"))
print("backup sha equal:", hashlib.sha256(io.open(BAK, "rb").read()).hexdigest() == h0)
