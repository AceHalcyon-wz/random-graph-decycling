# -*- coding: utf-8 -*-
"""R2281 atomic document update (AGENT.md 0.2 five-step, 0.5 write protocol)."""
import io
import os
import shutil

DOC = "随机图去环数.md"
IDX = "research/README.md"
BACK = "logs/backups/decycling_pre_r2281.md"
PLACE = "(__DL__,__DB__)"

NEW_LATEST = (
    r"最新 R = R2281-A。**队首判决**：旧下一动作（在 $(1,5)$ 类格把 $T_{\rm c}$ 写成 "
    r"$\sum_{\rm monomial}(\text{SOS in }Z_{uv},Z_{uw},Z_{vw},Z_5,Z_1)$ 并解 Wagner-型线性系统）"
    r"已由 Farkas 权 $w=(2,-2,-2,-2,2)$ 判无解：自由五计数环上 $\mathrm{in}_w(T_{\rm c})=-ne<0$，"
    r"故任何 $\sum_i\mu_iQ_i^2$（$\mu_i\succeq_{\rm coeff}0$）均不可表示。"
    r"$\mathcal K$ 的出口精确化为「携带 $ne$ 方向（$w$-幂 $4$）的图论等式乘子」，不再是搜索问题。"
)

NEW_NET = (
    r"净结论：边权环上多元 $N$ 与 Choe 余项 $R$ 的系数不必非负（$798$ 非退化例中 $164$ 例 $N$、"
    r"$95$ 例 $R$ 有负单项），但均匀特化 $1838/1838$ 全非负，故 R1192-A 的余项正性是单变量坍缩口径；"
    r"$4722/4722$ 个负多元单项有精确整数中点 witness，Newton 顶点判据未否证 Wagner。"
    r"$K_4$ 不相交对已得首张全权显式证书 $(x_1x_4-x_2x_3)^2+x_2x_3(1+x_2+x_3)+x_1x_4(1+x_1+x_4)$。"
    r"受限锥（带乘子二项平方、类计数线性组合平方、对角占优 Gram）在 $K_5/K_{3,3}/W_5/W_6$ 上有精确有理 Farkas 不可行证书。"
)

NEW_NEXT = (
    r"下一动作（唯一化，R2281-A）：① 在边权环找携带 $ne$ 的图论等式乘子（类律、Plücker、传递电流恒等式），"
    r"把 $T_{\rm c}$ 移出自由环；② 完备枚举三项及以上平方的证书锥并给 Farkas 或显式证书；"
    r"③ 把 $K_4$ 证书扩张为细分 $K_{2,2}$ 无穷族。两轮无实质推进则全部筹码移到 $\delta_{\rm H}\le C$ 的结构证明（$\tau$ 判据）。"
    r"并行靶不变：$3$-连通核 $Q(v)\succeq0$、$(U)$ 顶层计数比、fluid–Bethe 偏差 $0.041\theta_{RS}$。"
)

R_A = (
    r"**R2281-A（自由五计数环上 Wagner-型 SOS 的 Farkas 判死；PROVED）**：在 $\mathbb R[n,a,b,c,e]$ 中 "
    r"$T_{\rm c}=ab+ac+bc+c^2+cn-ne$ 不能写成有限和 $\sum_i\mu_iQ_i^2$，其中每个 $\mu_i$ 系数全非负"
    r"（特别地 $\mu_i$ 为单项式、系数正，即 Wagner 的 monomial 乘 square，arXiv:2610.00549 Conj 1.3）。"
    r"机制：暴露权 $w=(2,-2,-2,-2,2)$ 给六个指数 $w\cdot\gamma=-4,-4,-4,-4,0,4$，$ne$ 唯一最大，"
    r"故 $\mathrm{in}_w(T_{\rm c})=-ne$ 在正象限严格取负；任何 $\mathrm{in}_w(\mu_iQ_i^2)=\mathrm{in}_w(\mu_i)\mathrm{in}_w(Q_i)^2$ "
    r"逐点非负，更高 $w$-权层的逐点非负多项式之和若恒零则逐项为零，矛盾。"
    r"sympy 单参数代入 $x=s^w$ 给 $T_{\rm c}(s^w)=-s^4+1+4s^{-4}$（主项 $-1$）；"
    r"值级见证 $(n,a,b,c,e)=(T,1,1,1,T)$ 给 $4+T-T^2$，$T=3$ 为 $-2$。"
    r"门：`research/cert/r2290_no_go.py` 与 `r2290_no_go.json`（sympy 1.14 精确有理，$1$ 多项式乘 $6$ 指数）。"
    r"推论：旧队首「在 $(1,5)$ 类格解 Wagner-型 SOS 线性系统」判无解；任何可行证书须带图论等式乘子 $h_jE_j$"
    r"（$E_j$ 在图族上恒零），且至少一个乘子的 $w$-最高权层含 $ne$ 方向（$w$-幂 $4$），否则分离不变。"
    r"与旧结论关系：把 R2179-A(iv) 的「无 SONC/circuit/AM–GM 证书」加强为「无任意有限 $\sum_i\mu_iQ_i^2$"
    r"（$\mu_i\succeq_{\rm coeff}0$）」并给出可复核的 Farkas 权与定量出口；不触及边权环上的 Wagner 猜想"
    r"（五计数是边权环的多项式像，非自由变量）。"
)

R_B = (
    r"**R2281-B（多元一般权与均匀权的系数口径分离；COMPUTATIONALLY_VERIFIED）**：在 $\mathbb Z[w_e]$"
    r"（每边独立变量）上 $N=Z_{\neg X}Z_{\neg Y}-Z_HZ_{\rm BAD}$ 与 Choe 余项 $R=N-(Z_{D_1}-Z_{D_2})^2$ 的系数不必非负，"
    r"而均匀特化 $w_e\equiv t$ 后全非负。门：`research/cert/r2290_specialize.py` 与 `r2290_specialize.json`，"
    r"$1838$ 例（$n\le5$ 全部简单图的不交对前两对加具名图前三对），其中 $798$ 例非退化、$1040$ 例 $N\equiv0$；"
    r"$164$ 例 $N$ 有负单项、$95$ 例 $R$ 有负单项（$\min=-2$，$K_5$ 四个、$K_{3,3}$ 六个），"
    r"但 $N$ 与 $R$ 的均匀系数在 $1838/1838$ 例全非负；$K_5$ 给 $R(t)=2t^2+24t^3+84t^4+100t^5$，"
    r"$K_{3,3}$ 给 $R(t)=t^2+12t^3+64t^4+178t^5+258t^6+162t^7$。"
    r"$R$ 的两条独立表达式 $N-X^2$ 与 $Z_{Xo}Z_{Yo}+Z_D(Z_{Xo}+Z_{Yo}+Z_{\rm BAD})+4Z_{D_1}Z_{D_2}-Z_{XY}Z_{\rm BAD}$ "
    r"在 $1838/1838$ 例逐项相等。机制：负多元单项与同次正单项在 $t^{\vert\alpha\vert}$ 层精确相消，"
    r"且 $K_4,K_5$ 上 $Z_{D_1}(t)=Z_{D_2}(t)$ 使 Choe 平方在均匀权退化；故 R1192-A 的「余项系数全非负」"
    r"是单变量坍缩口径的事实，不构成多元单项式证书。与旧结论关系：不推翻 R1192-A（其门为均匀权），"
    r"只限定有效域，并把「高阶项精确相消」定位为可逐例复核的具体载体。"
)

R_C = (
    r"**R2281-C（$K_4$ 不相交对的首张全权显式 Wagner 证书；PROVED-恒等式加精确门）**：设 $H=K_{2,2}$，"
    r"边变量 $x_1=(0,2),x_4=(1,3)$ 属 $D_1$ 配对、$x_2=(0,3),x_3=(1,2)$ 属 $D_2$ 配对，则 "
    r"$N=(x_1x_4-x_2x_3)^2+x_2x_3(1+x_2+x_3)+x_1x_4(1+x_1+x_4)$，右端为一个平方加六个正单项，"
    r"故对一切正边权 $N\ge0$。$N$ 共 $9$ 个多元单项，唯一负项 $-2x_1x_2x_3x_4$ 的指数是 $(1,0,0,1)$ "
    r"与 $(0,1,1,0)$ 的中点（Newton 非顶点）；均匀特化 $N=2t^2+4t^3$ 与 R1203-B 的 $N_{\rm 简单}$ 逐位一致，"
    r"唯一 $-2$ 单项与 R1250 的 $K_4$ 读数逐位一致。门：`research/cert/r2290_cert_lp.py`、`r2290_gram_lp.py`、"
    r"`r2290_square_cert.py`（Fraction 精确复核加对角占优 Gram 的 LDL 分解），$K_4$ 三对 $3/3$ 可行；"
    r"两套独立引擎（六类分解与全图 Rayleigh 枚举）$12/12$ 零失配。与旧结论关系：在 Erickson 的 "
    r"series-parallel SOS 覆盖之外（$K_4$ 含 $K_4$ minor）给出闭式证书；本次检索（查询词 = "
    r"Wagner conjecture Rayleigh difference sum of squares general graph 2026）未发现针对该对的公开闭式证书，独有性不作主张。"
)

R_D = (
    r"**R2281-D（受限证书锥的精确 Farkas 不可行与 Newton 中点 witness；PROVED-有限 LP 加 "
    r"COMPUTATIONALLY_VERIFIED）**：在「带单项式乘子 $\delta\in\{0,1\}^m$ 的二项平方 "
    r"$w^\delta(w^p-w^q)^2$」的完备锥内，$K_5,K_{3,3},W_5,W_6,\mathrm{octa}$ 的多元 Rayleigh 差 $N$ 不可表示："
    r"LP 有精确有理 Farkas 向量 $y\ge0$ 使 $A^{\top}y\ge0$、$b^{\top}y<0$，五图依次为 "
    r"$-5/4,-17/13,-11/7,-64/35,-206/117$，全部用 Fraction 逐项复核。门：`research/cert/r2290_farkas.py` "
    r"与 `r2290_farkas.json`（$5$ 图乘 $150/64/108/570/2386$ 候选）。同类判否锥：类计数带符号线性组合平方"
    r"（$1173/1144/1114/1333$ 候选）、对角占优整数 Gram（$12$ 乘子分块）、秩一稀疏平方"
    r"（$\vert S\vert\le4$）在 $K_5,K_{3,3},W_5,W_6,\mathrm{octa},K_{3,4}$ 上全部不可行，而 $K_4$ 可行。"
    r"反面对照：精确中点 witness 门 `r2290_newton_exact.json` 在 $798$ 非退化例的 $4722$ 个负多元单项上给出 "
    r"$4722/4722$ 个整数中点 $\beta_1+\beta_2=2\alpha$（$0$ 失败），故无负单项落在 $\mathrm{New}(N)$ 的顶点，"
    r"Wagner 猜想的必要判据未被否证；由 $\delta=\beta_1\bmod2$、$p=(\beta_1-\delta)/2$、$q=(\beta_2-\delta)/2$ "
    r"每个负项都有合法二项平方，但正项预算全局冲突（Farkas 见证）。瓶颈精确化：任何证书必须含至少三项平方"
    r"或携带图论等式的乘子；这不是 Wagner 猜想的否证。"
)

KILL = (
    r"补充判死（R2281-A）：在自由五计数坐标环 $\mathbb R[n,a,b,c,e]$ 上解 Wagner-型 SOS 线性系统"
    r"（$\sum_i\mu_iQ_i^2$，$\mu_i\succeq_{\rm coeff}0$），Farkas 权 $w=(2,-2,-2,-2,2)$ 给 "
    r"$\mathrm{in}_w(T_{\rm c})=-ne<0$；亦不得把 R1192-A 的「余项系数全非负」从均匀权外推到多元一般权"
    r"（R2281-B 的 $95$ 例反证）。"
)

QUEUE = (
    r"当前队首（2026-11-05，R2281-A 判死后）：Wagner-型自由环 SOS 已形式化判无解；主靶改为在边权环上找携带 "
    r"$ne$ 方向的图论等式乘子（类律、Plücker、传递电流恒等式），或给出三项及以上平方的完备证书搜索；"
    r"并行推进把 R2281-C 的 $K_4$ 证书扩张成细分 $K_{2,2}$ 无穷族。若两轮无实质推进，全部筹码移到 "
    r"$\delta_{\rm H}\le C$ 的结构证明（度序近简并层数 $\tau$）。历史分层路线保留如下，不再作为主攻。"
)

REVIEW = (
    r"R2281 弧审稿结论（顶刊审稿人对抗审查，只写增量）。档次：自由环 Farkas 判死加口径分离加 $K_4$ 首张全权证书，"
    r"属可发表的结构性增量（RSA/CPC 短讯级），但不推进 P1a 的 $(U)+(L)$ 任何一个半边，期刊档次不变（二区）。"
    r"硬伤清单：① R2281-A 只否定自由五计数环，不能读作边权环上 Wagner 猜想或其蕴涵的否证，$K_4$ 证书正是反例，"
    r"手稿须显式写出「五计数是像、不是自由变量」；② R2281-D 的 Farkas 不可行只对所列有限锥成立，"
    r"三项及以上平方未完备枚举，不得升格为猜想否证；③ R2281-B 的门只覆盖 $n\le5$ 全简单图与 $m\le13$ 具名图，"
    r"$1040$ 例 $N\equiv0$ 已单列但未覆盖 $3$-连通稀疏 ER 核 $n\ge9$；④ Farkas 向量由浮点 LP 起算再有理化，"
    r"须附 Fraction 逐项验证（已附），否则属未核验机时数值；⑤ $K_4$ 证书的独有性须按 §6.3 定向重扫后再表述。"
    r"升档路径：① 在边权环找携带 $ne$（$w$-幂 $4$）的图论等式乘子，把 $T_{\rm c}$ 移出自由环；"
    r"② 完备枚举三项及以上平方锥并给 Farkas 或显式证书；③ 把 $K_4$ 证书扩张为细分 $K_{2,2}$ 无穷族；"
    r"④ 两轮无进展则把筹码移到 $\delta_{\rm H}\le C$ 的结构证明。改进以通过本审查为准，不以「与证书一致」为准。"
)

README_LINE = (
    r"- `cert/r2290_*.py` — R2281：自由五计数环 Farkas no-go、多元/均匀口径分离、$K_4$ 首张全权 Wagner 证书、"
    r"受限锥精确有理 Farkas 不可行、Newton 中点 witness（脚本与同名 JSON 均在 `research/cert/`）。"
)


def unique_idx(lines, prefix):
    hits = [i for i, l in enumerate(lines) if l.startswith(prefix)]
    assert len(hits) == 1, (prefix, hits)
    return hits[0]


def main():
    raw = open(DOC, "rb").read()
    assert not raw.startswith(b"\xef\xbb\xbf"), "BOM"
    assert b"\r" not in raw and b"\t" not in raw, "CR/tab"
    old_text = raw.decode("utf-8")
    old_lines = old_text.split("\n")
    shutil.copy2(DOC, BACK)

    L = list(old_lines)
    L[unique_idx(L, "最新 R = R2280-A。")] = NEW_LATEST
    L[unique_idx(L, "净结论：§12.5")] = NEW_NET
    L[unique_idx(L, "下一动作（唯一化，R2280-A(v)）：")] = NEW_NEXT
    i = unique_idx(L, "补充判死（2026-11 收口）：")
    L.insert(i + 1, KILL)
    L[unique_idx(L, "当前队首（2026-11-05，R2280-A 收口后）：")] = QUEUE
    i = unique_idx(L, "近期弧审稿结论（只留净判断）。")
    L.insert(i + 1, "")
    L.insert(i + 2, REVIEW)
    i = unique_idx(L, "残余现状（定稿）：")
    L.insert(i + 1, "")
    L.insert(i + 2, R_A)
    L.insert(i + 3, R_B)
    L.insert(i + 4, R_C)
    L.insert(i + 5, R_D)
    diff_at = i + 6
    L.insert(diff_at, PLACE)

    # iterate the self-referential diff line until stable
    for _ in range(6):
        cand = "\n".join(L).encode("utf-8")
        dl = len(L) - len(old_lines)
        db = len(cand) - len(raw)
        s = "(Δ行 %+d, ΔB %+d)" % (dl, db)
        if L[diff_at] == s:
            break
        L[diff_at] = s
    assert L[diff_at] != PLACE, "diff not resolved"
    new_text = "\n".join(L)
    new_bytes = new_text.encode("utf-8")

    # post-write four checks, in memory
    assert "|" not in new_text, "pipe"
    assert "\r" not in new_text and "\t" not in new_text
    assert new_bytes.decode("utf-8") == new_text
    odd = [(k + 1, l.count("$") % 2) for k, l in enumerate(L) if l.count("$") % 2]
    assert not odd, ("unbalanced $", odd[:5])
    assert len([l for l in L if l.startswith("**R2281-")]) == 4
    assert sum(1 for l in L if l.startswith("最新 R = R2281-A")) == 1
    assert sum(1 for l in L if l.startswith("当前队首（2026-11-05，R2281-A")) == 1

    with io.open(DOC, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(new_text)

    # script index sync
    rlines = open(IDX, "rb").read().decode("utf-8").split("\n")
    assert all(not l.startswith("- `cert/r2290_") for l in rlines)
    pos = len(rlines) - 1
    while pos > 0 and rlines[pos - 1] == "":
        pos -= 1
    rlines.insert(pos, README_LINE)
    with io.open(IDX, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(rlines))

    print("DIFF", L[diff_at])
    print("lines %d -> %d (delta %+d)" % (len(old_lines), len(L), len(L) - len(old_lines)))
    print("bytes %d -> %d (delta %+d)" % (len(raw), len(new_bytes), len(new_bytes) - len(raw)))
    print("backup", BACK)


if __name__ == "__main__":
    main()
