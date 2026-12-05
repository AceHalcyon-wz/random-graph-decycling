# -*- coding: utf-8 -*-
"""R2312 atomic update: Phi inertia + Farkas-weight no-go, the idempotent
e->c projection with the one-dimensional coefficientwise-obstacle identity,
six NEW object-source substitutions, and the closing common-component verdict
plus the new definition (terminal-centre compactification complex)."""
import io
import json
import os
import shutil

DOC = "随机图去环数.md"
IDX = "research/README.md"
BACK = "logs/backups/decycling_pre_r2312.md"
PLACE = "(__DL17__,__DB17__)"
HERE = os.path.dirname(os.path.abspath(__file__))

S = json.load(open(os.path.join(HERE, "r2312_projection.json"), encoding="utf-8"))["summary"]

R_I = (
    r"**R2312-A(i)（$\Phi$ 矩阵、惯性与 Farkas 权的负锥否证；PROVED-符号计算加 no-go）**："
    r"把 R2311-A(i) 的 $25$ 格表写成对称矩阵 $\Phi=(\Phi_{\alpha\beta})\in\mathbb Z^{5\times5}$，"
    r"则 $2T_{\rm c}=z^\top\Phi z$、$z=(n,a,b,c,e)$。"
    r"sympy 给特征多项式 $\lambda(\lambda-1)(\lambda+1)(\lambda^2-2\lambda-4)$，"
    r"特征值 $1+\sqrt5,1,0,-1,1-\sqrt5$，惯性 $(" +
    str(S["Phi_inertia"]["positive"]) + r"," + str(S["Phi_inertia"]["negative"]) +
    r"," + str(S["Phi_inertia"]["zero"]) + r")$："
    r"$T_{\rm c}$ 在自由五计数环上的**值级负锥是二维**。"
    r"R2281-A 的 Farkas 权 $w=(2,-2,-2,-2,2)$ 给 $w^\top\Phi w=" +
    str(S["w_Phi_w"]) + r">0$，故 $w$ **不在负锥**，"
    r"R2310-A 把暴露权与负方向并置的读法判否。"
    r"这是 §0.4(c) 的精确量化：系数级负性一维（(ii)）、值级负性二维，"
    r"二者由**图论等式截出的可实现剖面锥**联系，该锥即编码税的载体。"
    r"门：`r2312_projection.py`/JSON，sympy 精确谱与 $" +
    str(S["graph_gate_cases"]) + r"$ 个精确实例的分解门。"
)

R_II = (
    r"**R2312-A(ii)（$e\to c$ 幂等投影与一维障碍压缩；PROVED-恒等式加精确门）**："
    r"定义 $P(n,a,b,c,e)=(n,a,b,c+e,0)$，"
    r"即把全连通类 $e$ 搬进 $uw$ 类 $c$，是 R2311-A(iii) 劈裂在类空间的影子。"
    r"sympy 给 $P^2-P\equiv0$，且"
    r"$$T_{\rm c}(z)=T_{\rm c}(Pz)-z_e\big(2n+a+b+2c+z_e\big),$$"
    r"残差 $" + str(S["residual_obstacle_identity"]) + r"$；"
    r"在 $\mathrm{im}P=\{z_e=0\}$ 上 $T_{\rm c}(Pz)$ 的最小系数为 $" +
    str(S["Tc_on_imP_min_coeff"]) + r"$，"
    r"故 $T_{\rm c}\vert_{\mathrm{im}P}\succeq_{\rm coeff}0$ 无条件成立。"
    r"推论：$T_{\rm c}$ 的**全部系数级负性**恰是 $z_e$ 方向的一维障碍 "
    r"$z_e(2n+a+b+2c+z_e)$，零余量被压缩为单变量；"
    r"这闭合 R2311-A(iv) 三件残余的第一件——$\partial^\vee\partial$ 正投影性"
    r"在类空间影子上的部分，$P$ 是严格幂等投影。"
    r"门：`r2312_projection.py`/JSON，$" + str(S["graph_gate_cases"]) +
    r"$ 个精确实例上分解恒等式逐系数零残差，"
    r"$T_{\rm c}(Pz)$ 系数最小值 $" +
    str(min(S["graph_gate_TcP_min_coeffs"])) + r"$。"
    r"适用条件：只在五类计数环上成立；值级负锥二维（(i)），"
    r"故 $P$ 不给出值级平方范数，不得读作 $\mathcal K$ 已证。"
)

R_III = (
    r"**R2312-A(iii)（六个新对象源的逐字替换与失效点；定义加失效点）**："
    r"统一映射：森林换伪森林、边权换 $t$、图换 2-核、圈换环、层换剖面、余维换壳层。"
    r"(1) 源 perfectoid 空间（代数几何族，最不像）：「perfectoid 域是 Frobenius 在 "
    r"$K^\circ/p$ 上满射的完备赋值域；perfectoid 空间局部同构于 $\mathrm{Spa}(R,R^+)$」；"
    r"附加映射 赋值域换剖面环、Frobenius 换 $t\mapsto t^2$、$K^\circ/p$ 换壳层商 "
    r"$t^k/t^{k+1}$、$\mathrm{Spa}$ 换连通型谱。不合法，第 2 步失效："
    r"$t\mapsto t^2$ 把壳层 $k$ 送到 $2k$，是跨壳层倍化而非壳层内自映射，"
    r"$\mathbb Z[t]$ 特征零无 Frobenius 提升。缺 **壳层 Frobenius 提升**；需 $\delta$-环与棱柱上同调。"
    r"(2) 源 BGG 范畴 O（表示论族，最不像）：「$\mathcal O$ 是有限生成、"
    r"$\mathfrak h$-半单、局部 $\mathfrak n$-有限的 $\mathfrak g$-模满子范畴；"
    r"Verma 模 $M(\lambda)$ 有唯一不可约商 $L(\lambda)$」；"
    r"附加映射 $\mathfrak h$ 换壳层分次、$\mathfrak n$ 换加环算子、$M(\lambda)$ 换最外环生成的剖面、"
    r"$L(\lambda)$ 换不可约剖面。不合法，第 3 步失效：唯一不可约商依赖最高权向量被 "
    r"$\mathfrak n$ 杀死，本课题最外环剖面可继续加环、无极大元。缺 **最高权剖面／终止性**；"
    r"需 $(U)$ 侧的 $\beta$-一致上界给出偏序极大元。"
    r"(3) 源 力迫法（逻辑族，最不像）：「偏序 $\mathbb P$ 的泛型滤 $G$ 给扩张 $V[G]$；"
    r"$p\Vdash\varphi$ 则 $\varphi$ 在 $V[G]$ 成立」；"
    r"附加映射 偏序换壳层加厚、泛型滤换剖面、扩张换 2-核加环、$\varphi$ 换 $T_{\rm c}\succeq0$。"
    r"不合法，第 1 步失效：力迫要求泛型滤与所有稠密集相交，"
    r"壳层加厚只加环不改秩，负格 $(n,e)$ 一旦出现便不可被加厚消除。"
    r"缺 **改秩力迫条件**；需迭代力迫与相对化，力迫条件取 $\partial$ 本身。"
    r"(4) 源 Floer 同调（拓扑族，最不像）：「$CF(L_0,L_1)$ 由交点生成，"
    r"$\partial$ 计数伪全纯圆盘，$\partial^2=0$ 来自一维模空间紧化的退化边界」；"
    r"附加映射 交点换 $\mu$ 桶分拆、圆盘换终端中心劈裂、$\partial^2=0$ 换两次劈裂回原图、"
    r"紧化换壳层加厚。不合法，第 2 步失效：第一次劈裂把 $m$ 分为 $(m_X,m_Y)$，"
    r"第二次在 $m_X$ 上再劈产生第三个点，粘回只恢复一层，$\partial^2\ne0$。"
    r"缺 **劈裂模空间的紧化边界配对**；需热带曲线模空间的 Gromov 型紧化与边界成对。"
    r"(5) 源 Ghirlanda–Guerra 恒等式（统计物理族）：「replica 的 overlap 分布满足"
    r"超度量性 $R_{1,3}\ge\min(R_{1,2},R_{2,3})$」；"
    r"附加映射 replica 换森林对、overlap 换桶 $\mu$ 公共边重数、超度量性换五类秩偏序。"
    r"不合法，第 3 步失效：三终端连通型是**划分格**（传递性），满足半模性而非超度量性，"
    r"两个 overlap 无度量可比。缺 **连通型格的度量化**；需 $\mathbb R$-树与谱三元组。"
    r"(6) 源 Choquet 单纯形（分析族）：「紧凸集每点有唯一极大测度表示，"
    r"不变测度遍积分解为极值点积分」；"
    r"附加映射 紧凸集换可实现剖面锥、点换剖面 $z$、极大测度换 $\mu$ 桶分解、"
    r"极值点换类格。不合法，第 1 步失效：可实现剖面锥由图论等式截出，"
    r"非单纯锥，极值射线不线性无关，唯一表示不成立。"
    r"缺 **剖面锥的单纯性**；需 extended formulation 与多面体复杂度判定其面结构。"
)

R_IV = (
    r"**R2312-A(iv)（收口：同一构件判定与新定义；PROVED-判定加 GAP）**："
    r"六个缺件（壳层 Frobenius 提升、最高权剖面、改秩力迫条件、"
    r"劈裂紧化边界配对、连通型度量化、剖面锥单纯性）不是六件东西，"
    r"而是同一构件的六个投影：由 (ii) 的一维障碍恒等式，"
    r"$T_{\rm c}$ 的全部系数级负性都在 $z_e$（全连通类）方向，"
    r"六个失效分别要求该方向的**自映射、极大元、改秩、二次退化边界、度量、锥结构**，"
    r"即都要求把 $z_e$ 方向几何化为一个带紧化的一维模空间。"
    r"**新定义（终端中心紧化复形）**："
    r"$$\mathcal C_\bullet:\ 0\to\mathbb Z[t]\,\mathbf e_e\xrightarrow{\ \partial\ }"
    r"\mathbb Z[t]\,(\mathbf e_a\oplus\mathbf e_b\oplus\mathbf e_c)"
    r"\xrightarrow{\ \partial'\ }\mathbb Z[t]\,\mathbf e_n\to0,$$"
    r"$\partial$ 由 R2311-A(iii) 的劈裂给，$\partial'$ 由二次劈裂给，"
    r"$\partial'\partial=0$ 由**劈裂模空间的一维紧化边界成对**保证；"
    r"$P$ 是 $\mathcal C_\bullet$ 上的同伦投影，$T_{\rm c}$ 成为其分次 Euler 恒等式 "
    r"$T_{\rm c}(z)=T_{\rm c}(Pz)-z_e\,\partial'(\partial\mathbf e_e)$ 的系数读法。"
    r"所需新数学：热带曲线模空间的紧化与退化边界配对（非 $A_\infty$，"
    r"因 $\partial'\partial=0$ 是边界恒等式而非高阶同伦补偿）。"
    r"残余 `GAP`：紧化边界成对与 $\partial'$ 的显式构造未给，"
    r"$\mathcal K$ 与 $\delta_{\rm H}\le C$ 仍为条件推论。"
)

KILL = (
    r"补充判死（R2312-A）：禁止把 $P$ 的幂等性或 $T_{\rm c}\vert_{\mathrm{im}P}\succeq_{\rm coeff}0$ "
    r"读作 $\mathcal K$ 已证（值级负锥二维，(i)）；"
    r"禁止把 R2281-A 的 Farkas 权当 $\Phi$ 的负特征方向（$w^\top\Phi w=" +
    str(S["w_Phi_w"]) + r">0$）；"
    r"禁止在 $z_e=0$ 之外的方向上继续找系数级障碍（(ii) 已证其全在 $z_e$ 方向）；"
    r"禁止用 $A_\infty$ 高阶补偿 $\partial^2\ne0$（边界恒等式不是同伦关系）。"
)

QUEUE = (
    r"当前队首（2026-11-06，R2312-A 后）：① 构造劈裂模空间的一维紧化，"
    r"证明退化边界成对以给 $\partial'\partial=0$，并写出 $\partial'$；"
    r"② 由此把 $P$ 升为同伦投影、把 $T_{\rm c}$ 写成 $\mathcal C_\bullet$ 的"
    r"分次 Euler 恒等式，闭合 $\mathcal K$；"
    r"③ 由 $\ker P$ 的分次支撑同时取 $\delta_{\rm H}\le C$；"
    r"④ 低优先：$(U)$ 的 F24 余项定号、Cao 条件化 $\theta$、$\bar\pi$ 与 $\mathcal D$。"
    r"两项两轮无实质推进则回到 $(L)$ 的层熵律。"
    r"历史分层路线保留如下，不再作为主攻。"
)

REVIEW = (
    r"R2312 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：$\Phi$ 的精确谱、"
    r"Farkas 权负锥否证、$P$ 幂等与一维障碍压缩恒等式，属可复核的结构定理与"
    r"精确 no-go；六个跨族失效点收口到同一构件并给出新定义，"
    r"比前两轮的对象发明更具可判定性，但仍不含 P1a 定理，期刊档次不变（二区）。"
    r"硬伤清单：① (ii) 的恒等式是五类计数环上的初等代数分解，"
    r"增量在把全部系数级负性压到 $z_e$ 一维，不得宣称 $T_{\rm c}\succeq0$ 已证；"
    r"② (i) 的惯性 $(2,2,1)$ 是自由环上的值级结论，"
    r"与可实现剖面锥无关，不得与 (ii) 混为同一量词；"
    r"③ $w^\top\Phi w>0$ 只否证「$w$ 是负方向」，不否证 R2281-A 的 Farkas 分离本身；"
    r"④ (iii) 的六个替换只在指定映射下失效，换映射可能合法，须逐条带量词；"
    r"⑤ (iv) 的 $\partial'$ 与紧化边界成对**未构造**，"
    r"$\mathcal C_\bullet$ 目前只是复形形状而非复形，标 `GAP`；"
    r"⑥ $\mathcal K$ 与 $\delta_{\rm H}\le C$ 仍是条件推论，"
    r"不得由一维障碍恒等式循环推出。升档路径：① 紧化边界成对与 $\partial'$ 显式；"
    r"② $\partial'\partial=0$ 的严格证明；③ 分次 Euler 恒等式闭合 $\mathcal K$。"
    r"改进以通过本审查为准。"
)

README_ADD = (
    r"- `cert/r2312_projection.py` — R2312-A：$\Phi$ 的精确特征多项式与惯性 "
    r"$(2,2,1)$、Farkas 权 $w^\top\Phi w>0$ 的负锥否证、$e\to c$ 幂等投影 $P$、"
    r"一维障碍压缩恒等式与 $24$ 个精确实例的逐系数门；"
    r"另登记六个新对象源的逐字替换与终端中心紧化复形新定义。"
)

NEW_LATEST = (
    r"最新 R = R2312-A。**负性被压缩到一维**：R2312-A(i) 给 $\Phi$ 的精确谱"
    r"（特征值 $1+\sqrt5,1,0,-1,1-\sqrt5$、惯性 $(2,2,1)$），"
    r"并否证 Farkas 权 $w=(2,-2,-2,-2,2)$ 在负锥内（$w^\top\Phi w=16>0$）；"
    r"(ii) 给幂等投影 $P:(n,a,b,c,e)\mapsto(n,a,b,c+e,0)$ 与无条件恒等式 "
    r"$T_{\rm c}(z)=T_{\rm c}(Pz)-z_e(2n+a+b+2c+z_e)$，"
    r"$T_{\rm c}\vert_{\mathrm{im}P}\succeq_{\rm coeff}0$，"
    r"故全部系数级负性只在 $z_e$ 方向，闭合 R2311-A 正投影性的类空间影子；"
    r"(iii) 六个**新**跨族对象源全部失效，(iv) 判定六个缺件为同一构件"
    r"（全连通方向的几何化），写成本课题新定义**终端中心紧化复形 "
    r"$\mathcal C_\bullet$**，残余 GAP 为紧化边界成对与 $\partial'$。"
)

NEW_NET = (
    r"净结论：$T_{\rm c}$ 在新对象上已是无条件恒等式，且系数级障碍被证明"
    r"严格一维；六个跨族失效点共同指向把全连通方向 $z_e$ 几何化为带紧化的模空间，"
    r"该构件已被命名与定义，缺的只剩边界成对与 $\partial'$ 的显式构造。"
    r"P1a 未达成，$(U)$ 未动。"
)

NEW_NEXT = (
    r"下一动作（唯一化，R2312-A(iv)）：① 构造劈裂模空间一维紧化并证退化边界成对，"
    r"写出 $\partial'$ 与 $\partial'\partial=0$；"
    r"② 把 $T_{\rm c}$ 写成 $\mathcal C_\bullet$ 的分次 Euler 恒等式，闭合 $\mathcal K$；"
    r"③ 由 $\ker P$ 的分次支撑同时取 $\delta_{\rm H}\le C$；"
    r"④ 低优先 $(U)$ 的 F24 余项定号。两轮无实质推进则回到 $(L)$ 的层熵律。"
)


def one(lines, prefix):
    hits = [(i, l) for i, l in enumerate(lines) if l.startswith(prefix)]
    assert len(hits) == 1, (prefix, len(hits))
    return hits[0][0], hits[0][1]


def main():
    raw = open(DOC, "rb").read()
    assert not raw.startswith(b"\xef\xbb\xbf") and b"\r" not in raw and b"\t" not in raw
    shutil.copy2(DOC, BACK)
    lines = raw.decode("utf-8").split("\n")
    nb, baseb = len(lines), len(raw)

    for pre, new in (("最新 R = R2311-A。", NEW_LATEST),
                     ("净结论：$T_{\\rm c}$ 在新对象上已是无条件恒等式", NEW_NET),
                     ("下一动作（唯一化，R2311-A(iv)）：", NEW_NEXT)):
        i, _ = one(lines, pre)
        lines[i] = new

    i, _ = one(lines, "(Δ行 +8, ΔB +5923)")
    lines.insert(i + 1, "")
    for k, blk in enumerate((R_I, R_II, R_III, R_IV)):
        lines.insert(i + 2 + k, blk)
    lines.insert(i + 6, PLACE)

    i, _ = one(lines, "补充判死（R2311-A）：")
    lines.insert(i + 1, KILL)
    i, _ = one(lines, "当前队首（2026-11-06，R2311-A 后）：")
    lines[i] = QUEUE
    i, _ = one(lines, "R2311 弧审稿结论（顶刊审稿人对抗审查，增量）。")
    lines.insert(i + 1, REVIEW)

    marker = PLACE
    final = None
    for _ in range(6):
        cand = "\n".join(lines).encode("utf-8")
        s = "(Δ行 %+d, ΔB %+d)" % (len(lines) - nb, len(cand) - baseb)
        di, cur = one(lines, marker)
        if cur == s:
            final = s
            break
        lines[di] = s
        marker = s
        final = s
    assert final is not None
    text = "\n".join(lines)
    data = text.encode("utf-8")
    assert "|" not in text and "\r" not in text and "\t" not in text
    assert data.decode("utf-8") == text
    odd = [(k + 1, l.count("$") % 2) for k, l in enumerate(lines) if l.count("$") % 2]
    assert not odd, odd[:8]
    assert len([l for l in lines if l.startswith("**R2312-A(")]) == 4
    assert PLACE not in text
    with io.open(DOC, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)

    rl = open(IDX, "rb").read().decode("utf-8").split("\n")
    assert not any(x.startswith("- `cert/r2312_projection.py`") for x in rl)
    pos = len(rl) - 1
    while pos > 0 and rl[pos - 1] == "":
        pos -= 1
    rl.insert(pos, README_ADD)
    with io.open(IDX, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(rl))
    print("DIFF", final, "lines", nb, "->", len(lines),
          "bytes", baseb, "->", len(data))


if __name__ == "__main__":
    main()
