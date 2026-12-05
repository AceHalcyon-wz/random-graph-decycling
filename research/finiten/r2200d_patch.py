# -*- coding: utf-8 -*-
"""R2193-A doc patch: append R block, replace 0.0 status block, update 10.5/10.3/11.6.

Fixed-point on the (dl, db) ledger line so that the reported numbers are the
R block's own line/byte contribution.
"""
import io
import os
import shutil

DOC = "随机图去环数.md"
BAK = os.path.join("logs", "backups", "decycling_pre_r2193.md")

NEW00 = """最新 R = R2193-A。主靶：$(L)$ 的层剖面刚性形态——$F_K(\\lambda)=\\sum_{s\\le t_{\\max}}c_{t_{\\max}-s}\\lambda^{K-s}$ 的次数跨距恰为 $t_{\\max}$，而 $n\\le28$ 全部 $36$ 图给 $t_{\\max}\\le7$，故 $\\lambda$-倾斜只作用于 $\\le8$ 项整系数多项式；单点夹逼 $(\\mathbb E_{\\mu^{(\\lambda)}}[e]-e_{\\min})\\log\\frac1\\lambda\\le\\log(N_K/c_{t_{\\max}})=\\int_0^1(\\mathbb E_{\\mu^{(u)}}[e]-e_{\\min})/u\\,du$ 把 $(L)$ 的必要条件压到任一下临界活度（`GAP`）。并行靶不变：$3$-连通核 $Q(v)\\succeq0$、$\\mathrm{Var}_{\\mu_k}(\\pi_{\\rm add})=O(1/n)$、$(U)$ 顶层计数比；$(BL)$ 仍 `BLOCKED-BY-OPEN-CONJECTURE(Kahn)`。
净结论：R2193-A 给三条纸面结论（层剖面恒等、单点夹逼、度 $\\le1$ 顶点强制性与补集度下界 $\\bar d_B\\ge1+(r+i(G))/(n-k_{\\max})$ 及纯度数界 $E_0/n\\ge q^\\ast$）与一条结构性 no-go（$t_{\\max}=O(1)$ 下 $\\lambda$-倾斜无渐近杠杆，这是 R2192-A(vi-a) 的根源）。精确门：两独立实现对撞 $18/18$ 全 $(k,e)$ 直方图、$36$ 图 $1\\,358$ 个最大伪森林、$t_{\\max}\\in[0,7]$、$\\log(N_K/c_{t_{\\max}})\\le4.369$、$J(B)=r+t$ 与夹逼零违例、剥离恒等 $12/12$、mpmath 积分恒等 $18/18$ 误差 $0$；P1a 未闭合。
已证族（可直接引用）：割点零点与同块因子化（R2128-A/R2150-A/R2166-A）、2-和精确类律（R2174-A，含 $Y$ 项）、叶剥离（R2113-A）、终端无关块（R2115-A）、单圈合成（R2125-A）、$\\theta$ 显号分解（R2126-A/R2127-A）、圈族闭式（R2109-A）、VC-3 全线（R1939-A–R1949-A）、SP 全族（Erickson，R2167-A）、$K_4$ 闭式（R2170-A）、菱形四型（R2172-A）、任意长路细分 $K_4$ 的多元 MTP（R2179-A(iv)）、树槽判据与 $\\lambda$-倾斜内点望远镜（R2192-A）、层剖面恒等加单点夹逼加 $t\\ge i(G)$（R2193-A）。
机检边界：CP $42\\,124$、DC $22\\,886$、因子 $2$ 界 $140\\,808$ 值级加 $6\\,876$ 系数级、割点因子化 $120/120$、2-和核验 $24/24$；$T_{\\rm c}$ 系数门 $10\\,504+16\\,610$；$Q_3$ 的 $56$ 三元组 $5\\,577\\,260$ 单项；$\\Delta\\succeq0$ 穷举 $n\\le6$（$514\\,278$）与 $n=7$ 的 $2$-连通 $m\\le9$（$3\\,447\\,780$）；R2193 新增 $36$ 图 $1\\,358$ 个最大伪森林的 $(k,e)$ 全谱、$18$ 全直方图对撞、$12$ 剥离恒等、$18$ 积分恒等。
下一动作：① 用 $t\\ge i(G)$ 与剥离恒等把 $(L)$ 归约到 $i(G)=0$ 的剥后图并证 $t_{\\max}=O(1)$（$n\\le28$ 全成立），把 $F_K$ 压成有界次多项式；② 攻单层计数 $c_{t_{\\max}}=e^{o(n)}$ 与层比 $c_{t_{\\max}-s}/c_{t_{\\max}}=e^{o(n)}$；③ 给固定 $\\lambda$ 下 $\\mathbb E_{\\mu^{(\\lambda)}}[e]-e_{\\min}$ 的显式界（R2193-A(ii) 的必要条件形态）；④ 原有 ZCS/PCR 残余、$3$-连通核证书、$\\mathrm{Var}(\\pi_{\\rm add})$ 与 $(U)$ 顶层计数比不变。统计见 §12 末。"""

RB_HEAD = """**R2193-A（$\\lambda$-倾斜的层剖面刚性、单点夹逼与补集度下界；PROVED 加 COMPUTATIONALLY_VERIFIED 加 no-go）**

(i) 层剖面恒等（PROVED-一行）：由 $e(A)=|A|-t(A)$，在 $|A|=K=k_{\\max}$ 上 $\\lambda^{e(A)}=\\lambda^{K-t(A)}$，故记 $c_t=\\#\\{A\\in\\mathrm{PF}_K:t(A)=t\\}$、$t_{\\max}=\\max\\{t:c_t>0\\}$ 有
$$F_K(\\lambda)=\\sum_{s=0}^{t_{\\max}}c_{t_{\\max}-s}\\,\\lambda^{K-s},\\qquad \\deg F_K=K,\\quad \\deg_{\\min}F_K=K-t_{\\max}=e_{\\min},$$
即 $\\lambda$-倾斜的全部内容是"树分量个数"的单参数倾斜：$F_K$ 的非零项数 $=t_{\\max}+1$、次数跨距 $=t_{\\max}$。

(ii) 单点夹逼（PROVED-两行）：$\\Delta(\\lambda):=\\mathbb E_{\\mu^{(\\lambda)}}[e]-e_{\\min}$ 关于 $\\lambda$ 单调不减（指数族均值）。对 $0<\\lambda<1$，
$$\\Delta(\\lambda)\\,\\log\\frac1\\lambda\\ \\le\\ \\log\\frac{N_K}{c_{t_{\\max}}}\\ =\\ \\int_0^1\\frac{\\Delta(u)}{u}\\,du .$$
左端由 $\\Delta(u)\\ge\\Delta(\\lambda)$ 于 $[\\lambda,1]$ 得，右端即 R2192-A(iv)。故 $(L)\\Rightarrow$ 每个固定 $\\lambda\\in(0,1)$ 上 $\\Delta(\\lambda)=o(n)$：任一下临界活度的倾斜测度必须集中在近最小边数层（"跃迁落在 $\\lambda=1$"是 $(L)$ 的必要条件）。诚实项：$\\Delta(\\lambda)/\\lambda$ 不单调，故无配对的上界型夹逼；本条只给必要性。

(iii) 度 $\\le1$ 顶点的强制性（PROVED-一行）：$\\deg_G(v)\\le1$ 时对任意伪森林 $A$ 有 $d_A(v)\\le1$，由 R2147-A(i) 的判据 $d-t_S\\le1$ 得 $v$ 可加，故每个最大伪森林含全部 $V_{\\le1}$。于是 $t(A)\\ge i(G)$（$i$ 为孤立点数）、$e(A)\\le k_{\\max}-i(G)$，且 R1745-A 的赤字恒等式可加强为
$$\\sum_{b\\in B}(\\deg_Gb-1)=r(G)+t(A)+e(G[B])\\ \\ge\\ r(G)+i(G)+e(G[B]),\\qquad B=V\\setminus A .$$
三条推论。一（补集度下界）：$\\bar d_B\\ge1+\\frac{r(G)+i(G)}{n-k_{\\max}}$，$\\mathbb G(n,c/n)$ 上 whp 为 $1+\\frac{(c-2)/2+e^{-c}}{\\theta_{RS}(c)}$，即 $5.08/5.78/6.99/8.16/9.27$（$c=3/4/6/8/10$）——最小去环集的补集必须是高度数核。二（纯度数下界）：$k_{\\max}\\le n-q^\\ast$，$q^\\ast=\\min\\{q:\\text{前 }q\\text{ 个最大度之和}\\ge r+i(G)\\}$，$\\mathbb G(n,c/n)$ 上 $E_0/n\\ge q^\\ast_c=0.0832/0.1371/0.2111/0.2574/0.2891$（同 $c$ 序列，与 $\\ell(c)$ 之比稳定在 $0.63$–$0.68$）。该界被 $\\ell(2\\text{核})$ 支配，不改 §1；相对 R1743-A 的 $t\\ge0$ 版本增益 $+11.1\\%/+2.3\\%/\\approx0$。三（剥离精确性）：$N_{k_{\\max}}(G)=N_{k_{\\max}}(G-V_{\\le1})$ 且 $k_{\\max}(G)=k_{\\max}(G-V_{\\le1})+\\vert V_{\\le1}\\vert$，故 $(L)$ 在剥离下不变，可先化到 $i=0$。

(iv) 精确谱（COMPUTATIONALLY_VERIFIED；两独立实现对撞）：$n\\in\\{20,22,24,26,28\\}$、$c\\in\\{3,4\\}$ 共 $36$ 图、$1\\,358$ 个最大伪森林。$t_{\\max}\\in[0,7]$（分布 $0{:}3,1{:}4,2{:}7,3{:}7,4{:}6,5{:}5,6{:}3,7{:}1$）且不随 $n$ 增长；$\\log(N_K/c_{t_{\\max}})\\le4.369$；$\\Delta(1)\\le3.211$、$\\Delta(1/2)\\le2.348$、$\\Delta(1/4)\\le1.400$；$\\bar d_B\\in[3.750,7.667]$ 与 (iii) 的界 $[3.000,6.500]$ 相容 $36/36$。零违例项：$J(B)=r+t$ 恒等 $1\\,358/1\\,358$、(ii) 夹逼 $36/36$、R2192-A(iv) 积分恒等 $18/18$（$30$ dps，误差 $0$）、剥离恒等 $12/12$、全 $(k,e)$ 直方图对撞 $18/18$（$n\\le12$；zeta-max 位掩码对逐子集 DSU）。

(v) no-go（倾斜无杠杆的结构根源）：由 (i)(iv)，$t_{\\max}=O(1)$ 时 $F_K$ 是有界次（$\\le8$ 项）整系数多项式，故任何只经 $\\lambda$ 的恒等式——含 R2192-A(iii) 的望远镜与 (iv) 的积分表示——都只是这 $\\le8$ 个系数上的代数重排，原理上不能产生 $e^{\\Theta(n)}$ 量级的比较；这就是 R2192-A(vi-a)"纯倾斜夹逼无杠杆"的结构解释。同时否证一个自然猜测：$e_{\\min}$ 不在 $K-\\Theta(n)$ 处（否则 $\\Delta$ 有 $\\Theta(n)$ 的活动空间），而在 $K-O(1)$ 处。于是 $(L)$ 在该坐标下等价于"$t_{\\max}+1$ 个整数 $c_0,\\dots,c_{t_{\\max}}$ 各自 $e^{o(n)}$"，最重的一枚是 $t=t_{\\max}$ 层（最小边数层）。诚实项：$t_{\\max}=O(1)$ 只是 $n\\le28$ 的读数（`COMPUTATIONALLY_VERIFIED`），本身是淬火量、非定理；证出它只把 $F_K$ 压成有界次，仍需层计数的次指数性。

(vi) 与旧结论关系：R2192-A 的恒等式、三条 no-go 与状态不变；R1745-A 的赤字恒等式被 (iii) 加强（$t\\ge i(G)$ 替代 $t\\ge0$，并给 R1743-A 的度数界加线性项）；GAP-1 的 $(L)$ 侧新增"单点倾斜必要性 + 层数刚性"两条入口，R2192-A 队首的积分路线据此降级为"先证 $t_{\\max}=O(1)$ 再谈倾斜"。门：`research/finiten/r2200_teprofile.py`、`r2200b_brute.py`、`r2200c_sweep.py`；JSON `decycling_results/finiten/r2200_teprofile.json`、`r2200b_brute.json`、`r2200b_qstar.json`、`r2200c_sweep.json`。KILL-GATE：不命中"朴素/退火二阶矩"（本条为单图内精确剖面与确定性恒等）、"顶点族拟阵化"（不用拟阵）、"度数赤字/单子集边数松弛证 $(L)$"（(iii) 的界明确被 $\\ell(2\\text{核})$ 支配、只作结构约束）；库外检索（查询词 "maximum induced pseudoforest tree components minimal edge layer tilt"）未发现先例。$(L)$、$(U)$、Kahn、P1a 状态不变。"""

QUEUE_NEW = """队首（2026-11-05 第三十一次改写）：靶 $=$ $(L)$ 的层剖面刚性路线（R2193-A）。先用 $t\\ge i(G)$ 与剥离恒等 $N_{k_{\\max}}(G)=N_{k_{\\max}}(G-V_{\\le1})$ 化到 $i(G)=0$ 的剥后图，再证 $t_{\\max}=O(1)$（$n\\le28$ 的 $36$ 图全成立，最大值 $7$），使 $F_K$ 成为有界次（$\\le t_{\\max}+1$ 项）整系数多项式；于是 $(L)$ 等价于"$t_{\\max}+1$ 个整数 $c_0,\\dots,c_{t_{\\max}}$ 各自 $e^{o(n)}$"，主攻最重的 $t=t_{\\max}$ 层（最小边数层），并与全部层比 $c_{t_{\\max}-s}/c_{t_{\\max}}=e^{o(n)}$ 合并。可用工具：R2193-A(i)(ii) 的层剖面与单点夹逼、R2193-A(iii) 的补集度下界与剥离恒等、R2147-A 的顶层三分（叶像/死但可延拓/孤立极大）、R2177-A 的 2-支配、R2189 的 $s_{\\min}$、R2180-A 的 $\\pi_{\\rm add}$ 闭式。禁止项：纯 $\\lambda$-倾斜夹逼（R2192-A(vi-a) 判无杠杆，R2193-A(v) 给结构解释）、把 $e_{\\min}$ 当 $K-\\Theta(n)$（R2193-A(iv) 已否）、全面乘积化（D-365）、单层一阶矩、层和并集界、单标量 $f$ 乘积化（R2192-A(vi-c)）。原队首（R2192-A 的 $\\mathbb E_\\lambda[e]$ 显式率）降为次级靶，逐字保留于下一行。"""

REVIEW = """R2193 弧审稿（增量，针对 R2192 队首的杠杆审计）：本弧的价值是把 R2192-A 的倾斜路线由"待给的显式率"降级为"结构性无杠杆"，并给出替代入口。档次为瓶颈刻画级（二区骨架），可独立复核（两实现对撞加恒等式零误差）。硬伤：① (ii) 只给必要性，$\\Delta(\\lambda)/\\lambda$ 不单调使上界型夹逼缺失，故不能由"某个 $\\lambda$ 上 $\\Delta$ 小"反推 $(L)$；② (iii) 的补集度下界是必要条件的形状，其诱导的纯度数界 $q^\\ast_c$ 被 $\\ell(2\\text{核})$ 支配（比值 $0.63$–$0.68$，无表格增益），只能作结构约束与门；③ (iv) 的 $t_{\\max}\\le7$ 是 $n\\le28$ 的读数，$t_{\\max}$ 非 $n$-单调，不能外推为渐近定理；④ (v) 的"无杠杆"只裁决经 $\\lambda$ 的恒等式族，不排除把 $F_K$ 的系数与 $\\zeta_G$ 的零点或矩层级（R2191-A）耦合的新上界；⑤ 未触及 $(U)$ 顶层计数比与 $3$-连通核 $Q(v)\\succeq0$。升档路径：先证 $t_{\\max}=O(1)$（等价于"最大伪森林的树分量数被孤立点饱和到 $O(1)$ 余量"，可试 R2147-A(iii) 的三分解加 2-支配计数），再把 $c_{t_{\\max}}$ 写成"巨块选择数乘余量选择数"，用 R1746-A 的巨块单射（$8/10$）补齐为真单射后给上界。净判断：$(L)$、$(U)$、P1a 仍各自 `OPEN`，但 R2192 队首的失败模式已被形式化并换轨。"""


def build_rblock():
    tail = "（Δ行 $+DL$，ΔB $+DB$）"
    s = RB_HEAD + "\n" + tail
    for _ in range(6):
        nl = s.count("\n") + 1
        nb = len(s.encode("utf-8"))
        t = "（Δ行 $+%d$，ΔB $+%d$）" % (nl, nb)
        s2 = RB_HEAD + "\n" + t
        if s2 == s:
            break
        s = s2
    return s


def main():
    src = io.open(DOC, encoding="utf-8", newline="").read()
    n0 = src.count("\n")
    b0 = len(src.encode("utf-8"))

    RBLOCK = build_rblock()
    lines = src.split("\n")

    assert lines[8].startswith("最新 R = R2192-A。")
    assert lines[12].startswith("下一动作：① 给")
    assert lines[13] == ""
    lines = lines[:8] + NEW00.split("\n") + lines[13:]

    i7 = lines.index("## 7 严格上界机器")
    assert lines[i7 - 1].startswith("（Δ行 $+22$，ΔB $+5784$）")
    lines = lines[:i7] + RBLOCK.split("\n") + [""] + lines[i7:]

    iq = None
    for i, x in enumerate(lines):
        if x.startswith("队首（2026-11-05 第三十次改写）"):
            iq = i
            break
    assert iq is not None and "R2192-A(iii)(iv)" in lines[iq]
    head, rest = lines[iq].split("：", 1)
    lines[iq] = "次级靶（原队首，2026-11-05 第三十次改写）：" + rest
    lines = lines[:iq] + QUEUE_NEW.split("\n") + [""] + lines[iq:]

    joined = "\n".join(lines)
    key = "故两条非独立残余。"
    assert joined.count(key) == 1, joined.count(key)
    add = ("故两条非独立残余。R2193-A 补两条入口：(a) 单点倾斜必要性 "
           "$\\Delta(\\lambda)\\log\\frac1\\lambda\\le\\log(N_K/c_{t_{\\max}})$（任一固定下临界活度即足）；"
           "(b) 层数刚性 $F_K$ 的次数跨距 $=t_{\\max}\\le7$（$n\\le28$），"
           "故 $(L)$ 等价于 $t_{\\max}+1$ 个层计数各自 $e^{o(n)}$。")
    joined = joined.replace(key, add)
    lines = joined.split("\n")

    i12 = lines.index("## 12 当前状态、依赖地图与下一步")
    lines = lines[:i12] + REVIEW.split("\n") + [""] + lines[i12:]

    out = "\n".join(lines)
    assert "\r" not in out
    shutil.copy2(DOC, BAK)
    io.open(DOC, "w", encoding="utf-8", newline="\n").write(out)
    b1 = len(out.encode("utf-8"))
    n1 = out.count("\n")
    print("lines %d -> %d (d=%+d)" % (n0, n1, n1 - n0))
    print("bytes %d -> %d (d=%+d)" % (b0, b1, b1 - b0))
    print("pipe-start rows", sum(1 for x in out.split("\n") if x.lstrip().startswith("|")))
    print("dollar parity", out.count("$") % 2 == 0)


if __name__ == "__main__":
    main()
