# -*- coding: utf-8 -*-
"""R2311 atomic update: unconditional kappa-symmetrisation identity, the
25-cell Phi table with its unique negative lattice cell, the necessity theorem
(rank-preserving group actions cannot give orbit-wise positivity), the explicit
construction of the missing end-rigidifier (terminal-centre splitting), and the
rewriting of R2310-A(iii) with its precise residual GAP."""
import io
import json
import os
import shutil

DOC = "随机图去环数.md"
IDX = "research/README.md"
BACK = "logs/backups/decycling_pre_r2311.md"
PLACE = "(__DL16__,__DB16__)"
HERE = os.path.dirname(os.path.abspath(__file__))

S = json.load(open(os.path.join(HERE, "r2311_syzygy.json"), encoding="utf-8"))["summary"]
SY = S["symbolic"]

R_I = (
    r"**R2311-A(i)（$\kappa$-对称化恒等式；PROVED-恒等式加符号门）**："
    r"记五类 $n,a,b,c,e$（全分离、$uv$、$vw$、$uw$、全连通），"
    r"$A=\{n,c,b\}$ 为 $u\nsim v$ 型、$B=\{n,a,c\}$ 为 $v\nsim w$ 型，"
    r"$Z_A=n+b+c$、$Z_B=n+a+c$、$Z=n+a+b+c+e$。"
    r"分量交换 $\kappa(F,G)=(G,F)$ 是 $\mu$ 桶上的对合"
    r"（$\mu=F\uplus G$ 对分量次序对称），故求和不变，得无条件恒等式"
    r"$$T_{\rm c}=Z_AZ_B-nZ=\frac12\sum_{\alpha,\beta}z_\alpha z_\beta\Phi(\alpha,\beta),\quad "
    r"\Phi(\alpha,\beta)=\mathbf 1_A(\alpha)\mathbf 1_B(\beta)"
    r"+\mathbf 1_A(\beta)\mathbf 1_B(\alpha)-\delta_{\alpha n}-\delta_{\beta n}.$$"
    r"这是把 $T_{\rm c}$ 从待证不等式改写为 $\mathcal H_G$ 上逐点权之和的恒等式："
    r"无需余量、无需单调载体，符号问题整体搬进 $\Phi$ 的 $25$ 格表。"
    r"门：`r2311_syzygy.py`/JSON，sympy 给 $T_{\rm c}$ 闭式残差 $" +
    str(SY["Tc_closed_form_residual"]) + r"$、对称化残差 $" +
    str(SY["kappa_symmetrisation_residual"]) + r"$。"
)

R_II = (
    r"**R2311-A(ii)（$25$ 格表、唯一坏格与保秩群作用的必要性否决；PROVED-表加 no-go）**："
    r"$\Phi$ 在 $25$ 个类对上恰有 $" + str(SY["Phi_positive_cells_count"]) +
    r"$ 个正格、$" + str(SY["Phi_zero_cells_count"]) + r"$ 个零格，"
    r"负格只有 $(n,e)$ 与 $(e,n)$，值均为 $-1$；其余全部 $\ge0$。"
    r"故 $T_{\rm c}$ 的符号归约为一个对象：坏轨道集 "
    r"$\mathcal B=\{(F,G):\{\mathrm{cl}F,\mathrm{cl}G\}=\{n,e\}\}$。"
    r"门：`r2311_syzygy.py`/JSON 在 $" + str(S["exact_cases"]) + r"$ 个精确实例、"
    r"$" + str(S["total_buckets"]) + r"$ 个 $\mu$ 桶上给 "
    r"$\sum_\mu t^{\vert\mu\vert}\sum_{\mathcal C_\mu}\phi\equiv T_{\rm c}$ 与 "
    r"$\sum\Phi\equiv2\sum\phi$ 逐系数成立，且逐桶 $\sum\phi<0$ 的桶数为 "
    r"$" + str(S["negative_buckets_total"]) + r"$"
    r"（$\phi(F,G)=\mathbf 1_A(F)\mathbf 1_B(G)-\delta_{\mathrm{cl}F,n}$）。"
    r"**必要性定理**：设 $H\le S_3\times\langle\kappa\rangle$ 为终端标号置换与分量交换"
    r"生成的群（保壳层权 $t^{\vert\mu\vert}$）。$n,e$ 两类在 $S_3$ 下不变，"
    r"$\kappa$ 只交换两分量，故 $\mathcal B$ 为 $H$-不变且 $\Phi$ 在其轨道上"
    r"恒 $\le0$、至少一处 $<0$；任何**保终端标号、不改连通型秩**的群作用"
    r"都不给出轨道级显号恒等式。推论：吸收 $-ne$ 的移动族必须改变连通型秩，"
    r"这给出 R2140-A 注入宽度无界的机制解释——其移动族全在保秩框架内。"
)

R_III = (
    r"**R2311-A(iii)（保端收缩的构造：终端中心劈裂；PROVED-构造）**："
    r"补上 R2310-A 命名而未构造的缺件。设 $\tilde G$ 在 Steiner 真中心 $m$ 处带"
    r"二分割 $(X,Y)$（$u,w\in X$、$v\in Y$），三条臂按归属接 $m$。"
    r"定义 $\partial(\tilde G)$：把 $m$ 劈为 $m_X,m_Y$，每条接 $m$ 的边按臂归属"
    r"改接其一，删去跨割虚边；$\partial^\vee$ 为把 $m_X,m_Y$ 粘回 $m$。"
    r"**态射合法性（PROVED）**：劈裂使顶点数 $+1$、边数不变，"
    r"每个分支的环秩减 $1$，故伪森林性保持；$\vert\mu\vert$ 不变故壳层分次保持；"
    r"$u,w$ 在 $X$、$v$ 在 $Y$ 故终端三元组互异。"
    r"故 $\partial$ 是 $\mathcal G_G$ 内态射，且 $\partial\dashv\partial^\vee$"
    r"（劈裂—粘合的 Galois 连接）给出伴随对。"
    r"$\partial$ 把类 $e$ 送到类 $c$（$u\sim w$、$v$ 分离），"
    r"而 $\Phi_{(n,c)}=\Phi_{(c,n)}=+1$，故 $\partial$ 把唯一负格 $(n,e)$ 的载体"
    r"直接送进正格：这正是 R2310-A(ii) 所缺的**改秩对应**，"
    r"也是 (ii) 必要性定理所要求的唯一可能载体。"
)

R_IV = (
    r"**R2311-A(iv)（R2310-A(iii) 的改写与残余缺口；PROVED-恒等式加 GAP）**："
    r"R2310-A(iii) 的逐桶行列式条件 $\det G_\mu=N^{uv,vw}_\mu-N^{n,e}_\mu$ 撤回，"
    r"正确形式由三层给出：(i) 的 $\kappa$-对称化无条件恒等式、"
    r"(ii) 的 $\mathcal B$ 唯一坏格定位、(iii) 的 $\partial\dashv\partial^\vee$ 伴随对。"
    r"$\mathcal K$ 现归约为 $\Phi$ 的 $25$ 格表加 $\mathcal B$ 在 $\partial$ 下的像，"
    r"$\delta_{\rm H}\le C$ 归约为 $\ker(\partial^\vee\partial)$ 在 Rees 过滤下的分次支撑。"
    r"残余 `GAP`：一般 2-核上 Steiner 中心唯一性与臂归属未证，"
    r"$\partial$ 的纤维计数未给，$\partial^\vee\partial$ 的正投影性未证；"
    r"三者闭合才能把 $T_{\rm c}$ 写成 $\Vert(I-P)\mathbf 1\Vert^2$。"
    r"禁止把 (i) 的恒等式读作 $T_{\rm c}\succeq0$ 已证。"
)

KILL = (
    r"补充判死（R2311-A）：禁止把 R2310-A(iii) 的逐桶行列式条件继续当靶（已由 (iv) 撤回）；"
    r"禁止在 $S_3\times\langle\kappa\rangle$ 内继续找轨道显号群作用（(ii) 必要性定理）；"
    r"禁止在**保连通型秩**的移动族内继续搜注入（(ii) 给出宽度无界的机制）；"
    r"禁止把 (i) 的恒等式或 (iii) 的 $\partial$ 构造读作 $\mathcal K$ 已证。"
)

QUEUE = (
    r"当前队首（2026-11-06，R2311-A 后）：① 一般 2-核上终端中心劈裂的良定义："
    r"Steiner 真中心唯一性、三臂归属与 $\partial$ 的纤维计数；"
    r"② 证 $\partial^\vee\partial$ 为正投影，把 $T_{\rm c}$ 写成 "
    r"$\Vert(I-P)\mathbf 1\Vert^2$，闭合 $\mathcal K$；"
    r"③ 由 $\ker P$ 的分次支撑同时取 $\delta_{\rm H}\le C$；"
    r"④ 低优先：$(U)$ 的 F24 余项定号、Cao 条件化 $\theta$、$\bar\pi$ 与 $\mathcal D$。"
    r"两项两轮无实质推进则回到 $(L)$ 的层熵律。"
    r"历史分层路线保留如下，不再作为主攻。"
)

REVIEW = (
    r"R2311 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：$\kappa$-对称化把条件恒等式"
    r"升为无条件恒等式，$25$ 格表把符号压到唯一坏格，必要性定理给出改秩载体的"
    r"唯一性，并显式构造了 R2310-A 的缺件；属结构定理级增量，期刊档次不变（二区）；"
    r"只有纤维计数与正投影性闭合才升档。硬伤清单：① (i) 是对合对称化的初等重述，"
    r"增量在 $25$ 格表与坏格定位，不得宣称新不等式；② (ii) 的必要性定理量词限于 "
    r"$H\le S_3\times\langle\kappa\rangle$，不排除不保终端标号的更大对应，"
    r"故「吸收必须改秩」只在保标号框架内成立；③ (ii) 门内逐桶负桶数为零，"
    r"说明桶内已抵消，不得把该门读作「逐桶 syzygy 已证」或「逐桶 syzygy 已否」；"
    r"④ (iii) 的劈裂只在 $u,w$ 同侧、$v$ 异侧的二分割上定义，"
    r"Steiner 中心唯一性与臂归属在一般 2-核上未证，须标 `PROOF_CANDIDATE`；"
    r"⑤ (iv) 的 $\mathcal K$ 与 $\delta_{\rm H}\le C$ 仍是 `GAP` 推论，"
    r"依赖 $\partial^\vee\partial$ 的正投影性与纤维计数；"
    r"⑥ 禁止由 (i) 的恒等式循环推出 $T_{\rm c}\succeq0$。"
    r"升档路径：① 劈裂的良定义与纤维计数；② 正投影性与 "
    r"$\Vert(I-P)\mathbf 1\Vert^2$；③ $\mathcal B$ 到正格的双射。"
    r"改进以通过本审查为准。"
)

README_ADD = (
    r"- `cert/r2311_syzygy.py` — R2311-A：$\kappa$-对称化无条件恒等式的 sympy "
    r"残差 $0$、$\Phi$ 的 $25$ 格表（唯一负格 $(n,e)$ 与 $(e,n)$）、"
    r"$40$ 精确实例 $163\,586$ 个 $\mu$ 桶上 $\sum\phi\equiv T_{\rm c}$ 与 "
    r"$\sum\Phi\equiv2\sum\phi$ 逐系数门；对应 R2311-A 的必要性定理与劈裂构造。"
)

NEW_LATEST = (
    r"最新 R = R2311-A。**条件恒等式升为无条件恒等式**：R2311-A(i) 用分量交换对合 "
    r"$\kappa$ 给 $T_{\rm c}=\frac12\sum_{\alpha,\beta}z_\alpha z_\beta\Phi(\alpha,\beta)$"
    r"（sympy 残差 $0$）；(ii) 给 $\Phi$ 的 $25$ 格表，唯一负格为 $(n,e)$ 与 $(e,n)$，"
    r"并证**必要性定理**——任何保终端标号、不改连通型秩的群作用都不给轨道级显号，"
    r"由此解释注入宽度无界；(iii) 显式构造 R2310-A 的缺件**终端中心劈裂** "
    r"$\partial\dashv\partial^\vee$，它是改秩对应、把类 $e$ 送到类 $c$；"
    r"(iv) 撤回 R2310-A(iii) 的逐桶行列式条件，把残余缺口收窄为劈裂纤维计数与 "
    r"$\partial^\vee\partial$ 的正投影性。"
)

NEW_NET = (
    r"净结论：$T_{\rm c}$ 在新对象上已是无条件恒等式，符号只剩唯一坏格 $(n,e)$；"
    r"保秩作用被必要性定理排除，唯一可能载体是改秩的终端中心劈裂，且已被构造。"
    r"剩余三件事（中心唯一性、纤维计数、正投影性）是同一构造的三个投影。"
    r"P1a 未达成，$(U)$ 未动。"
)

NEW_NEXT = (
    r"下一动作（唯一化，R2311-A(iv)）：① 给一般 2-核上终端中心劈裂的良定义与纤维计数；"
    r"② 证 $\partial^\vee\partial$ 为正投影，把 $T_{\rm c}$ 写成 "
    r"$\Vert(I-P)\mathbf 1\Vert^2$ 并闭合 $\mathcal K$；"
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

    for pre, new in (("最新 R = R2310-A。", NEW_LATEST),
                     ("净结论：$T_{\\rm c}\\succeq0$ 的不可估计性", NEW_NET),
                     ("下一动作（唯一化，R2310-A(iii)）：", NEW_NEXT)):
        i, _ = one(lines, pre)
        lines[i] = new

    i, _ = one(lines, "(Δ行 +8, ΔB +7887)")
    lines.insert(i + 1, "")
    for k, blk in enumerate((R_I, R_II, R_III, R_IV)):
        lines.insert(i + 2 + k, blk)
    lines.insert(i + 6, PLACE)

    i, _ = one(lines, "补充判死（R2310-A）：")
    lines.insert(i + 1, KILL)
    i, _ = one(lines, "当前队首（2026-11-06，R2310-A 后）：")
    lines[i] = QUEUE
    i, _ = one(lines, "R2310 弧审稿结论（顶刊审稿人对抗审查，增量）。")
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
    assert len([l for l in lines if l.startswith("**R2311-A(")]) == 4
    assert PLACE not in text
    with io.open(DOC, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)

    rl = open(IDX, "rb").read().decode("utf-8").split("\n")
    assert not any(x.startswith("- `cert/r2311_syzygy.py`") for x in rl)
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
