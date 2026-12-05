# -*- coding: utf-8 -*-
"""R2307 atomic update: alternating-region bicycle crossing lemma, exact
delta_H gate with two independent engines, and the precise residual GAP."""
import io
import shutil

DOC = "随机图去环数.md"
IDX = "research/README.md"
BACK = "logs/backups/decycling_pre_r2307.md"
PLACE = "(__DL12__,__DB12__)"

R_I = (
    r"**R2307-A(i)（交替区自行车穿跨引理；PROVED-三行加精确门）**："
    r"设 $B,B'$ 为两个最小去环集（$V\setminus B$、$V\setminus B'$ 为最大伪森林），"
    r"$C=V\setminus(B\cup B')$、$S=B\setminus B'$、$T=B'\setminus B$、"
    r"$\vert S\vert=\vert T\vert=d$、$\delta_{\rm H}=2d$。伪森林即 $(1,1)$-稀疏"
    r"（每个连通分量至多一个圈），对顶点遗传。对每个 $s\in S$：$B-\{s\}$ 不是去环集"
    r"（否则 $B$ 非最小），故 $G[V\setminus(B-\{s\})]=G[C\cup T\cup\{s\}]$ 含自行车 $W$"
    r"（满足 $e(W)>\vert W\vert$ 的极小点集）；$W$ 必含 $s$（否则 "
    r"$W\subseteq C\cup T=V\setminus B$ 为伪森林），且 $G[C\cup\{s\}]\subseteq "
    r"V\setminus B'=C\cup S$ 为伪森林，故 $W$ 必含 $T$ 中顶点。对 $t\in T$ 对称。"
    r"推论：辅助二分图 $\Gamma\subseteq S\times T$（$s\sim t$ 当且仅当某穿跨自行车同含二者）"
    r"两侧最小度 $\ge1$，每个 $s$ 的阻塞证书必须跨到另一侧的最优解，"
    r"故 $\delta_{\rm H}$ 不再是任意两解的黑箱距离，而由局部自行车穿跨数控制；"
    r"且 $s\mapsto W_s$ 单射（$W_s\subseteq C\cup T\cup\{s\}$ 恰含一个 $S$ 点），给出 "
    r"$d\le\#\{\text{极小自行车}\}$ 的确定性计数入口。"
    r"门：`r2307_bicycle_cross.py`/JSON，$36$ 个 ER 图（$n=8..14$、$c=3,4,6$）"
    r"$5\,481$ 对最小去环集、$12\,209$ 个 $s$ 顶点上阻塞失败 $0$、去 $T$ 后仍伪森林 "
    r"$0$、极小自行车不含 $T$ 点 $0$；极小穿跨自行车大小 $4..9$、均值 $5.059$、"
    r"含 $T$ 点数 $1..5$。与旧结论关系：不依赖 Kahn、不依赖层剖面与自由能，"
    r"是 $\delta_{\rm H}$ 路线上第一条纯图论局部引理；R2240-A/R2271-A 此前只有"
    r"充分性陈述与有限读数。"
)

R_II = (
    r"**R2307-A(ii)（$\delta_{\rm H}$ 的独立精确引擎与增长率门；COMPUTATIONALLY_VERIFIED）**："
    r"`r2307_delta_h.py`/JSON 用极小自行车分支的 FPT 精确枚举全部最小去环集"
    r"（分支正确性：每个去环集必须击中每个极小自行车；仅按单圈分支不完备，"
    r"因伪森林允许每分量恰一个圈），贪心上界加深度剪枝；"
    r"第二引擎为全顶点子集枚举加 DSU 圈计数，$18/18$ 逐位一致"
    r"（$E_0$、最优解数、$\delta_{\rm H}$ 三项）。$56$ 个 ER 图（$n=12..36$、"
    r"$c=3,4$）给平均 $\delta_{\rm H}$ 依次 $3.75,4.00,6.00,5.75,7.00,6.75,7.25$，"
    r"最大 $\delta_{\rm H}$ 依次 $6,6,10,8,10,12,12$，$\max\delta_{\rm H}/n$ 由 "
    r"$0.5$ 降到 $0.333$，全部实例 $\delta_{\rm H}\le12$，最优解个数 $1..195$ 无指数增长；"
    r"$n\ge32$、$c=4$ 的单图搜索节点达 $455\,981$，无截断实例。"
    r"另在 $6$ 个图上精确验证 $\delta_{\rm H}(G)=\delta_{\rm H}(C_2)$ 与 "
    r"$E_0(G)=E_0(C_2)$ 各 $6/6$（2-核规模 $n_c=10..16$），把 §0.3(iv) 的纯 "
    r"$C_2$ 泛函结论升到解空间直径层。判读：有限 $n$ 上 $\delta_{\rm H}$ 随 $n$ "
    r"至多对数式增长且与 $n$ 之比严格下降，支持 $\delta_{\rm H}=o(n/\log n)$，"
    r"但 $n\le36$ 不构成渐近定理。"
)

R_III = (
    r"**R2307-A(iii)（新缺口的可判定形态；GAP）**：由 (i) 的 $\Gamma$ 两侧最小度 $\ge1$，"
    r"$\delta_{\rm H}=o(n/\log n)$ whp 可由「穿跨自行车条数关于 $(S,T)$ 一致为 "
    r"$o(n/\log n)$」推出；该条数是 $\mathbb G(n,c/n)$ 上带两个伪森林约束的条件计数，"
    r"不是裸图上的自行车总数（裸图极小自行车在 $k=\Theta(n)$ 上指数多，朴素一阶矩为空）。"
    r"残余缺口的精确形式：给 $\mathbb E[\#\{(B,B',W)\}]$ 的上界，其中 $B,B'$ 为最小"
    r"去环集、$W$ 为 $G[C\cup T\cup\{s\}]$ 内穿跨 $S,T$ 的极小自行车，且 "
    r"$V\setminus B$、$V\setminus B'$ 同时为伪森林；两个伪森林约束使该期望不能写成 "
    r"$c^{k}/n$ 型裸一阶矩，须由 (ii) 的解空间计数或 $\lambda$-倾斜望远镜"
    r"（R2192-A）承担。P1a 仍需 $(U)$。"
)

KILL = (
    r"补充判死（R2307-A）：禁止把「按单圈分支」当去环集 FPT 的正确分支"
    r"（伪森林允许每分量一个圈，必须按极小自行车分支）；禁止用裸图极小自行车总数的"
    r"一阶矩界 $\delta_{\rm H}$（$k=\Theta(n)$ 上指数多，界为空）；"
    r"禁止把 $n\le36$ 的 $\delta_{\rm H}\le12$ 当 $\delta_{\rm H}=O(1)$ 的证明；"
    r"禁止把 R2307-A(i) 移植到极大伪森林或近似最优解（证明只用到基数最小性）。"
)

QUEUE = (
    r"当前队首（2026-11-06，R2307-A 后）：① 给 R2307-A(iii) 的条件期望上界："
    r"在 $\mathbb G(n,c/n)$ 上数三元组 $(B,B',W)$，两个伪森林约束与穿跨自行车同时成立，"
    r"目标 $\mathbb E[\#]=e^{o(n)}$ 或 $\delta_{\rm H}=o(n/\log n)$ whp，由 R2240-A 得 $(L)$；"
    r"② 把 R2307-A(i) 的 $\Gamma$ 最小度升级为交替区连通块尺寸的结构界"
    r"（对称差分量与 2-核短圈配对）；③ 并行低优先：Cao 条件化 $\theta$、"
    r"局部类型有限化率误差、$\bar\pi$ 与 $\mathcal D$、$(U)$ 顶层计数比与 F24 余项。"
    r"单项两轮无实质推进则把全部筹码压到 $(U)$ 的 F24。历史分层路线保留如下，不再作为主攻。"
)

REVIEW = (
    r"R2307 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：交替区自行车穿跨引理是 "
    r"$\delta_{\rm H}$ 路线上第一条不依赖 Kahn 与自由能的纯图论结构引理，"
    r"加两台独立精确引擎与 $56$ 图增长率门，属机制与证据级增量，不含 P1a 定理，"
    r"期刊档次不变（二区）；只有 R2307-A(iii) 的条件期望上界闭合才升档。"
    r"硬伤清单：① (i) 只给 $\Gamma$ 两侧最小度 $\ge1$，不给出度或自行车条数的上界，"
    r"不能直接推出 $\delta_{\rm H}=o(n)$；② (ii) 的 $56$ 图、$n\le36$ 与 2-核对撞 "
    r"$6$ 例都是有限门，$\delta_{\rm H}\le12$ 的外推不是定理，须标 "
    r"`COMPUTATIONALLY_VERIFIED`；③ FPT 引擎虽经 $18/18$ 独立对撞，"
    r"$n\ge32$、$c=4$ 单图节点达 $455\,981$，更大规模须给复杂度界，"
    r"不得把可行性当可扩展性；④ (iii) 明确裸一阶矩为空但未给替代的条件计数方法，"
    r"属 `GAP` 而非路线设计；⑤ 三行证明依赖「最小去环集」的基数最小性，"
    r"对近似解或极大伪森林不成立，不可移植到 R2173-A(iii)。"
    r"升档路径：① 用 (ii) 的解空间计数承担两个伪森林约束给三元组期望上界；"
    r"② 把 $\Gamma$ 的连通块与 2-核短圈配对得结构界；③ 二者均失败则转 $(U)$ 的 "
    r"F24 余项定号。改进以通过本审查为准。"
)

README_ADD = (
    r"- `cert/r2307_delta_h.py` / `r2307_bicycle_cross.py` — R2307-A：最小去环集的"
    r"极小自行车分支 FPT 精确枚举、全顶点子集独立引擎 $18/18$ 对撞、"
    r"$56$ 个 ER 图 $n=12..36$ 的 $\delta_{\rm H}$ 增长率与 2-核不变性 $6/6$；"
    r"交替区自行车穿跨引理 $36$ 图 $5\,481$ 对 $12\,209$ 顶点零违例。"
)

NEW_LATEST = (
    r"最新 R = R2307-A。**$\delta_{\rm H}$ 路线首次结构化**：R2307-A(i) 给交替区自行车"
    r"穿跨引理（每个 $s\in S$ 的阻塞自行车必含 $T$ 中顶点、对 $T$ 对称，$\Gamma$ 两侧"
    r"最小度 $\ge1$），三行证明、$36$ 图 $5\,481$ 对 $12\,209$ 个 $s$ 顶点零违例；"
    r"R2307-A(ii) 用 FPT 极小自行车分支加全子集独立引擎 $18/18$ 对撞，在 $56$ 个 ER 图 "
    r"$n=12..36$ 上给 $\delta_{\rm H}$ 均值 $3.75\to7.25$、最大 $\le12$、"
    r"$\max\delta_{\rm H}/n$ 由 $0.5$ 降到 $0.333$，并精确验证 "
    r"$\delta_{\rm H}(G)=\delta_{\rm H}(C_2)$ $6/6$；R2307-A(iii) 把残余缺口写成"
    r"带两个伪森林约束的三元组条件期望上界，标 `GAP`。"
)

NEW_NET = (
    r"净结论：R2306-A 关闭证书弧后，$\delta_{\rm H}\le C$ 是唯一与 $\mathcal K$ 独立的 "
    r"$(L)$ 入口；R2307-A 把该入口从「有限读数加充分性陈述」推进到「纯图论局部引理"
    r"加两台精确引擎」，并把剩余困难精确化为一条条件计数不等率。"
    r"Kahn 值级 $\lambda=1$ 仍公开、$(U)$ 仍未动，P1a 未达成。"
)

NEW_NEXT = (
    r"下一动作（唯一化，R2307-A(iii)）：① 在 $\mathbb G(n,c/n)$ 上给 "
    r"$\mathbb E[\#\{(B,B',W)\}]$ 的上界，两个伪森林约束用 R2307-A(ii) 的解空间计数"
    r"或 $\lambda$-倾斜望远镜承担，目标 $\delta_{\rm H}=o(n/\log n)$ whp；"
    r"② 把 $\Gamma$ 的穿跨自行车与 2-核短圈配对得交替区连通块尺寸结构界；"
    r"③ 并行低优先保留 Cao 条件化 $\theta$、局部类型有限化率误差、"
    r"$\bar\pi$ 与 $\mathcal D$、$(U)$ 顶层计数比。两轮无实质推进转 $(U)$ 的 F24 余项定号。"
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

    for pre, new in (("最新 R = R2306-A。", NEW_LATEST),
                     ("净结论：R2306-A 把", NEW_NET),
                     ("下一动作（唯一化，R2306-A(iv)）：", NEW_NEXT)):
        i, _ = one(lines, pre)
        lines[i] = new
    # remove the duplicated blank line left after the R2306 stats line
    i, _ = one(lines, "文档统计：唯一权威")
    assert lines[i + 1] == "" and lines[i + 2] == ""
    del lines[i + 2]

    i, _ = one(lines, "(Δ行 +11, ΔB +8106)")
    lines.insert(i + 1, "")
    for k, blk in enumerate((R_I, R_II, R_III)):
        lines.insert(i + 2 + k, blk)
    lines.insert(i + 5, PLACE)

    i, _ = one(lines, "补充判死（R2306-A）：")
    lines.insert(i + 1, KILL)
    i, _ = one(lines, "当前队首（2026-11-06，R2306-A 后）：")
    lines[i] = QUEUE
    i, _ = one(lines, "R2306 弧审稿结论（顶刊审稿人对抗审查，增量）。")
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
    assert len([l for l in lines if l.startswith("**R2307-A(")]) == 3
    assert PLACE not in text
    with io.open(DOC, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)

    rl = open(IDX, "rb").read().decode("utf-8").split("\n")
    assert not any(x.startswith("- `cert/r2307_delta_h.py`") for x in rl)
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
