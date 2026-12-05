# -*- coding: utf-8 -*-
"""Atomic AGENT.md 0.2 five-step update for R2192-A.

Single writer, one backup, one write.  Verification: pipes, CR, VT,
dollar parity of every new line, R-block size, and final fingerprint.
"""
import hashlib
import io
import json
import os
import re
import shutil
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DOC = os.path.join(ROOT, "随机图去环数.md")
FP = os.path.join(ROOT, "logs", "doc_fingerprint.json")
BAK = os.path.join(ROOT, "logs", "随机图去环数.pre_r2192.md")


def fp(txt):
    ids = re.findall(r"R(\d{4})", txt)
    return dict(lines=txt.count("\n"), bytes=len(txt.encode("utf-8")),
                maxR=max(int(x) for x in ids), distinctR=len(set(ids)),
                sha256=hashlib.sha256(txt.encode("utf-8")).hexdigest())


RBODY = r'''**R2192-A（边活度倾斜的内点望远镜与树槽判据；PROVED 加 COMPUTATIONALLY_VERIFIED 加 no-go）**

(i) 树槽判据（PROVED）：设 $A$ 为伪森林、$v\notin A$，$C_1,\dots,C_q$ 为 $G[A]$ 中与 $v$ 相邻的分量，$t_{\rm conn}$ 为其中树分量数，$d=d_A(v)$. 则 $A\cup\{v\}$ 为伪森林 $\iff d\le t_{\rm conn}+1$；证明为合并后分量的环秩等于 $d-q+(q-t_{\rm conn})=d-t_{\rm conn}$，要求其 $\le1$. 故极伪森林的每个外部点满足 $d\ge t_{\rm conn}+2\ge2$，R2177-A 的 $2$-支配是 $t_{\rm conn}=0$ 的特例. 门：$35\,780$ 个精确图（$n\le6$ 全标号图、$n=7..9$ 随机、圈与 $\theta$ 与 $K_{a,b}$ 族）上 $7\,268\,323$ 个 $(A,v)$ 对零违例，networkx 独立引擎抽样 $1\,817$ 对零违例.

(ii) 分量—边数恒等式（PROVED）：$A$ 伪森林时 $e(A)=\vert A\vert-t(A)$，$t(A)$ 为 $G[A]$ 的树分量数；与 R1745-A 合并得，对 $B=V\setminus A$、$r(G)=m-n$，$t(A)=\sum_{b\in B}(\deg_G(b)-1)-r(G)-e(G[B])$. 令 $J(B)=\sum_B(\deg_G(b)-1)-e(G[B])$、$J_{\max}$ 为其在 $\vert B\vert=n-K$ 上的最大值，则 $e_{\min}(K)=m-J_{\max}$，且 $F_K(\lambda)$ 的系数恰是合法补集上 $J_{\max}-J(B)$ 的分布. 门：$2\,240\,275$ 个伪森林上两式零失配，$57\,278$ 个顶层系数分层零失配.

(iii) 内点望远镜（PROVED）：令 $F_k(\lambda)=\sum_{A\in\mathrm{PF}_k}\lambda^{e(A)}$、$a_\lambda(A)=\sum_{v\notin A,\,A+v\ \mathrm{pf}}\lambda^{d_A(v)}$、$\pi_k(\lambda)=\big(\sum_{A\in\mathrm{PF}_k}\lambda^{e(A)}a_\lambda(A)\big)\big/\big((n-k)F_k(\lambda)\big)$. 双计数给 $(k+1)F_{k+1}(\lambda)=\sum_{A\in\mathrm{PF}_k}\lambda^{e(A)}a_\lambda(A)$，故对**每个** $k\le k_{\max}$ 与每个 $\lambda>0$
$$F_k(\lambda)=\binom nk\prod_{j<k}\pi_j(\lambda).$$
$\lambda=1$ 且 $k=K$ 退化为 $\log N_K=\log\binom nK+\sum_{j<K}\log\pi_j$；$k<K$ 与 $\lambda\ne1$ 给出 §10.4 要求的**内点恒等式**（有限 $\lambda$、非顶壳、两侧显式非负计数），不依赖插值、凹性、单调性或局部因子分解. 门：$924\,415$ 次层递推与 $178\,900$ 次顶层乘积零残差（$5$ 个有理 $\lambda$）；sympy 无除法形态 $F_K\prod_{j<K}(n-j)F_j=\binom nK\prod_{j<K}\mathrm{num}_j$ 在 $6$ 个具名图上逐系数为零；不交并因子化给 $n\le35$、$k<K$ 的 $4$ 个 $\lambda$ 门全过，内点层最多 $12$ 个非零系数.

(iv) 矩积分表示（PROVED）：设 $e_{\min}$ 为 $F_K$ 的最低次、$c$ 为其首系数，$\mathbb E_\lambda[e]=\lambda F_K'(\lambda)/F_K(\lambda)$ 为 $\mu_K^{(\lambda)}\propto\lambda^{e(A)}$ 下的边数均值（由 (ii) 等价 $t(A)=K-e(A)$ 的分量数矩，即 R1747-C 与 Gupta 的接口），则
$$\log N_K=\log c+\int_0^1\frac{\mathbb E_\lambda[e]-e_{\min}}{\lambda}\,d\lambda.$$
门：mpmath $50$ 位在 $6$ 图与 $n\le35$ 的非退化内点层上最大误差 $2.1\times10^{-55}$，内点层为 $0$. 这把 $\mathrm{gap}$ 化为 $\lambda$ 从 $0$ 到 $1$ 的一阶矩积分，是 X2（局部 LDP 加指数倾斜）首次落成的精确接口；剩余 `GAP` 为 $\mathbb E_\lambda[e]$ 的显式率.

(v) $s_{\min}$ 的确定性下界（PROVED）：任意含电路的图满足 $s_{\min}(G)\ge \mathrm{girth}(G)+1$，因 $e(B)>\vert B\vert$ 蕴含 $G[B]$ 有两条不同环，第二条至少添一顶点. 这补上 R2189-A(ii) 审稿硬伤①的**下界方向为逐图定理**；上界方向仍停留在一阶矩可能性，不得升格. 门：$26\,127$ 个含电路精确图零违例，$4\,407/6\,000$ 取等.

(vi) 三条 no-go 与瓶颈（PROVED 加 COMPUTATIONALLY_VERIFIED）：(a) 纯倾斜的单项式夹逼 $\lambda^{-K}F_K(\lambda)\ge N_K$ 在 $\lambda\in(0,1]$ 的最优点恒为 $\lambda=1$（退化为恒等式），因 $F_K(\lambda)\lambda^{-K}=\sum_t c_t\lambda^{-t}$ 随 $\lambda$ 递减，故 (iii) 不能单独产生 $N_K$ 的新上界，杠杆只能来自跨层的 $\mathbb E_\lambda[e]$ 率；(b) 不交并时 $N_K(\bigsqcup_iG_i)=\prod_iN_K(G_i)$、$\mathrm{gap}$ 按 $\vert V_i\vert/n$ 加权可加，而 $s_{\min}$ 取各块最小，二者函数形态不同，故 R2189-A(iii) 的“同源”只能作尺度级归并、不能作定量恒等式（R2189 审稿硬伤③）；$K_4$ 的 $r=2..4$ 单点粘合给 $N_K=1,1,5$（$\log N_K/n\le0.124$），与不交并的 $4^r$ 形成判别性对照；(c) R2176-A 的乘积化核 $c_j(f)=jf^{j-1}(1-f)+f^j$ 对 $\pi_{K-1}(1)$ 的偏差符号随 $s_{\min}$ 翻转：$s_{\min}=4$ 时均值 $+0.179$、$s_{\min}\ge6$ 时 $-0.012$ 至 $-0.019$（$6\,000$ 图），故单标量 $f$ 的剖面律不足以统一到 $\mathrm{gap}=o(n)$.

(vii) KILL-GATE 与状态：本 $\lambda$ 是**顶点伪森林集的边活度**，与 R1721-C 的分量尺寸偏置指数、R1722-B 的对数次模倾斜、R1721-B 的 $\alpha=1$ 行列式模型均不同源；本轮不调用单调性、凹性、局部因子分解或 BGT/FL 插值，故 §10.2 相应判死不适用. 库外检索（pseudoforest vertex subset edge activity generating function telescope 等）未发现先例，仅命中伪森林 $(1,0)$-稀疏定义与随机正则去环数文献. 但 (iv) 的 $\lambda\to0$ 端仍含分量尺寸重数 $\prod_C\vert C\vert$（R1213-B 的 $\alpha$ 门），$\mu_K^{(\lambda)}$ 在 $\kappa_q$ 超临界的簇展开收敛性未知，与 §2.6 畸变 $\sigma(c)$ 同源，故不得据本条宣称绕过 (O3) 编码税或闭合 $(L)$. $(L)$、$(U)$、Kahn、P1a 状态不变；R2189、R2190、R2191 的结论不变.

门：`research/finiten/r2192_telescope.py`、`r2192_lambda_moment.py`；JSON `decycling_results/finiten/r2192_telescope.json`、`r2192_lambda_moment.json`；独立引擎为 DSU 加诱导边数、networkx 抽样、sympy 多项式、mpmath 高精度积分、不交并整数多项式卷积五路.'''

REVIEW = r'''R2192 弧审稿（增量，针对“深挖 2189 与跨领域反哺”）：本弧从 R1745-A 的 $e(A)=\vert A\vert-t(A)$、R2189 的 $s_{\min}$ 与 §10.4 的判据出发，造出有限 $\lambda$、非顶壳、两侧显式非负的内点恒等式，把 $\mathrm{gap}$ 归约为边数一阶矩积分，并给三条判别性 no-go；形式判据已命中，五路独立引擎齐备，档次为路线设计级增量。硬伤清单：① (iii) 是双计数望远镜，$\lambda=1$ 退化为已知恒等式，$\lambda\ne1$ 未给任何新的可算量；(vi-a) 自己证明纯倾斜夹逼无杠杆，故本弧的“杠杆”全部押在 (iv) 未证的 $\mathbb E_\lambda[e]$ 率上，与 R1738-A 的“只提供表述”同型，须标为路线设计而非证明推进；② $\mu_K^{(\lambda)}$ 在 $\lambda<1$ 仍处 $\kappa_q$ 超临界簇区，局部弱极限与簇展开收敛性未知，$\lambda\to0$ 端 $F_K$ 退化为最小边数层，$\prod_C\vert C\vert$ 重数未消失，与 R1213-B 的 $\alpha$ 门、(O3) 编码税、§2.6 畸变 $\sigma(c)$ 同源，不得声称绕过；③ 大 $n$ 门全部来自不交并与单点粘合，$K$ 层 $F_K$ 只剩单项式，非退化性只在内点层 $k<K$ 出现（最多 $12$ 个非零项），这些图不是 ER 且 $\mathrm{gap}>0$，不能据此推断 ER 的 $\mathrm{gap}=0$；④ $s_{\min}\ge\mathrm{girth}+1$ 是两行平凡界，只补下界方向，R2189-A(ii) 的上界仍非严格，$\Theta(\log_\kappa n)$ 常数未定；⑤ (vi-c) 的偏差翻转只在 $n\le8$ 的 $6\,000$ 图上测到，$s_{\min}=4$ 与 $\ge6$ 的分桶受小图尺寸限制，不能外推到 $s_{\min}=\Theta(\log n)$；⑥ 本弧未触及 $(U)$ 顶层计数比、$\mathrm{Var}(\pi_{\rm add})$ 与 3-连通核 $Q(v)\succeq0$，P1a 未闭合。升档路径：把 $J(B)=\sum_B(\deg-1)-e(G[B])$ 写成 Poisson 度与内部边的局部 LDP 鞍点，先给 $F_K(\lambda)$ 系数的显式率，再经 (iv) 积分回到 $\lambda=1$；或证明 $\mu_K^{(\lambda)}$ 的簇展开在 $\lambda\le1$ 一致收敛并给 cavity 一阶矩闭式。改进以通过本审查为准，不以恒等式成立或数值吻合为准。
'''

STATE = r'''最新 R = R2192-A。主靶：$(L)$ 的边活度倾斜内点望远镜 $F_k(\lambda)=\binom nk\prod_{j<k}\pi_j(\lambda)$（对一切 $k\le k_{\max}$、$\lambda>0$ 精确），并用 $\log N_K=\log c+\int_0^1(\mathbb E_\lambda[e]-e_{\min})/\lambda\,d\lambda$ 把 $\mathrm{gap}$ 归约为 $\mu_K^{(\lambda)}$ 下边数一阶矩的显式率（`GAP`）。并行靶不变：$3$-连通核 $Q(v)\succeq0$、$\mathrm{Var}_{\mu_k}(\pi_{\rm add})=O(1/n)$、$(U)$ 顶层计数比；$(BL)$ 仍 `BLOCKED-BY-OPEN-CONJECTURE(Kahn)` 但只属该路线。
净结论：R2192-A 给出 §10.4 要求的首个有限 $\lambda$、非顶壳、两侧显式非负的内点恒等式，并给树槽判据 $d\le t_{\rm conn}+1$、$s_{\min}\ge\mathrm{girth}+1$ 的确定性下界、三条 no-go（倾斜夹逼无杠杆、不交并 $\mathrm{gap}$ 可加与 $s_{\min}$ 取最小不同函数、$c_j(f)$ 偏差符号随 $s_{\min}$ 翻转）。精确门 $35\,780$ 图、$7\,268\,323$ 个 $(A,v)$ 对、$924\,415$ 层递推零违例，sympy $6$ 图多项式零残差，mpmath 误差 $\le2.1\times10^{-55}$，$n\le35$ 内点层全过；R2191 的 ZCS 退火执行版仍 `FALSE`；P1a 未闭合。
已证族（可直接引用）：割点零点与同块因子化（R2128-A/R2150-A/R2166-A）、2-和精确类律（R2174-A，含 $Y$ 项）、叶剥离（R2113-A）、终端无关块（R2115-A）、单圈合成（R2125-A）、$\theta$ 显号分解（R2126-A/R2127-A）、圈族闭式（R2109-A）、VC-3 全线（R1939-A–R1949-A）、SP 全族（Erickson，R2167-A）、$K_4$ 闭式（R2170-A）、菱形四型（R2172-A）、任意长路细分 $K_4$ 的多元 MTP（R2179-A(iv)）、树槽判据与 $\lambda$-倾斜内点望远镜（R2192-A）。
机检边界：CP $42\,124$ 例、DC $22\,886$ 例、因子 $2$ 界 $140\,808$ 值级加 $6\,876$ 系数级、割点因子化 $120/120$、五图因子 $288$ 例、2-和精确核验 $24/24$、参考 profile 四组 $\mu$；$T_{\rm c}$ 系数门 $10\,504+16\,610$；$Q_3$ 全部 $56$ 三元组 $5\,577\,260$ 单项；$\Delta\succeq0$ 穷举 $n\le6$（$514\,278$ 例）与 $n=7$ $2$-连通 $m\le9$（$3\,447\,780$ 例）；R2179 新增精确有理门 $5/5$ 有限 $n$ 恒等、$9\,504$ 例五计数图册、$27/99/319/979$ 多元单项、$4/4$ 转移恒等、$1\,236$ 例近侧三证书；R2181 新增 $6\,104\,064$ 个 $(A,v)$ 对零违例与 sympy 母函数恒等；R2192 新增 $35\,780$ 图、$7\,268\,323$ 对树槽门、$924\,415$ 层递推、$178\,900$ 顶层乘积、$n\le35$ 内点层与五路独立引擎.
下一动作：① 给 $\mathbb E_\lambda[e]$ 在 $\mu_K^{(\lambda)}$ 下的显式率（cavity 一阶矩加簇展开收敛），用 R2192-A(iv) 的积分闭合 $\mathrm{gap}$；② 判定 $\lambda\to0$ 端分量尺寸重数 $\prod_C\vert C\vert$ 是否被倾斜消去（R1213-B 的 $\alpha$ 门）；③ 把 $J(B)$ 分布写成局部 LDP 鞍点，给 $F_K$ 系数的显式率；④ 原有 ZCS/PCR 残余、$3$-连通核证书、$\mathrm{Var}(\pi_{\rm add})$ 与 $(U)$ 顶层计数比靶不变. 文档统计见 §12 末.'''

QUEUE_OLD_PREFIX = "队首（2026-11-05 第二十九次改写）："
QUEUE_NEW = r'''队首（2026-11-05 第三十次改写）：靶 $=$ $(L)$ 的边活度倾斜内点望远镜（R2192-A(iii)(iv)）：$F_k(\lambda)=\binom nk\prod_{j<k}\pi_j(\lambda)$ 对一切 $k\le k_{\max}$、$\lambda>0$ 精确，$\mathrm{gap}=\frac1n\log N_K$ 由 $\log N_K=\log c+\int_0^1(\mathbb E_\lambda[e]-e_{\min})/\lambda\,d\lambda$ 归约为 $\mu_K^{(\lambda)}$ 下边数一阶矩 $\mathbb E_\lambda[e]$ 的显式率；等价的分层形态为 $J(B)=\sum_B(\deg-1)-e(G[B])$ 上的局部 LDP 鞍点. 可用工具：树槽判据 $d\le t_{\rm conn}+1$（R2192-A(i)）、$e(A)=\vert A\vert-t(A)$ 与 $J(B)$ 分层（R2192-A(ii)）、R1745-A 赤字恒等式、R2189 的 $s_{\min}$、R1747-C 的分量数矩接口、X2 局部 LDP 加指数倾斜、X10 容器加簇展开. 禁止项：纯倾斜单项式夹逼（R2192-A(vi-a) 已判无杠杆）、单标量 $f$ 乘积化（R2192-A(vi-c)）、全面乘积化（D-365）、单层一阶矩、层和并集界、把 $\lambda\to0$ 端当无重数模型（R1213-B）. 原队首降为次级靶，其九项队列与全部禁止项逐字保留于下一行。'''


def main():
    s = io.open(DOC, encoding="utf-8", newline="").read()
    before = fp(s)
    if os.path.exists(FP):
        ref = json.load(io.open(FP, encoding="utf-8"))
        assert ref == before, ("doc_guard mismatch", ref, before)
    pipes0 = s.count("|")
    assert "\r" not in s and "\v" not in s

    # build R block with self-consistent (Delta lines, Delta bytes)
    dl = RBODY.count("\n") + 2
    db = len(RBODY.encode("utf-8")) + 40
    for _ in range(6):
        diffln = "（Δ行 $+%d$，ΔB $+%d$）" % (dl, db)
        db = len(RBODY.encode("utf-8")) + 1 + len(diffln.encode("utf-8")) + 1
        dl = RBODY.count("\n") + 2
    RB = RBODY + "\n" + diffln + "\n"
    print("R block: delta lines", dl, "delta bytes", db)

    new_texts = [RB, REVIEW, STATE, QUEUE_NEW]
    for t in new_texts:
        assert "|" not in t, "pipe character in new text"
        for ln in t.split("\n"):
            assert ln.count("$") % 2 == 0, ("dollar parity", ln[:120])

    # 1. append the R block at the end of section 6 (before section 7)
    anchor7 = "\n## 7 严格上界机器\n"
    assert s.count(anchor7) == 1
    s = s.replace(anchor7, "\n" + RB + "## 7 严格上界机器\n", 1)

    # 2. in-place replacement of the state block (5 lines, 9..13)
    old_state_start = "最新 R = R2191-A。主靶："
    i0 = s.find(old_state_start)
    assert i0 >= 0
    # state block ends right before "### 0.1 对象"
    i1 = s.find("\n### 0.1 对象", i0)
    assert i1 > i0
    s = s[:i0] + STATE + "\n" + s[i1:]

    # 3. queue head
    j0 = s.find(QUEUE_OLD_PREFIX)
    assert j0 >= 0
    j1 = s.find("\n", j0)
    old_line = s[j0:j1]
    assert old_line.startswith(QUEUE_OLD_PREFIX)
    # demote the old head to a secondary target, keeping every word of it
    tail = old_line[len(QUEUE_OLD_PREFIX):]
    secondary = "次级靶（原队首，2026-11-05 第二十九次改写）：" + tail
    assert "|" not in secondary and secondary.count("$") % 2 == 0
    s = s[:j0] + QUEUE_NEW + "\n" + secondary + s[j1:]

    # 4. review in 11.6, inserted before section 12
    anchor12 = "\n## 12 当前状态、依赖地图与下一步\n"
    assert s.count(anchor12) == 1
    s = s.replace(anchor12, "\n" + REVIEW + anchor12, 1)

    # 5. statistics line in 12.10
    assert s.count("约 2653 行") == 1
    newlines = s.count("\n")
    s = s.replace("约 2653 行", "约 %d 行" % newlines, 1)

    # integrity checks
    assert s.count("|") == pipes0, (s.count("|"), pipes0)
    assert "\r" not in s and "\v" not in s
    assert s.count("**R2192-A（") == 1
    assert s.count("R2192 弧审稿") == 1
    after = fp(s)
    print("before", before)
    print("after ", after)
    assert after["maxR"] == 2192, after
    assert after["bytes"] > before["bytes"]

    shutil.copy2(DOC, BAK)
    with io.open(DOC, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(s)
    # re-read to confirm byte-exact
    s2 = io.open(DOC, encoding="utf-8", newline="").read()
    assert s2 == s
    assert fp(s2) == after
    print("WROTE", DOC, "backup", BAK)
    print("final", json.dumps(fp(s2), ensure_ascii=False))


if __name__ == "__main__":
    main()
