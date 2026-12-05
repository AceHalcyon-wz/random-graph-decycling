# -*- coding: utf-8 -*-
"""Append R2193-A(vii) and correct the R2193 review's upgrade path."""
import io
import os
import shutil

DOC = "随机图去环数.md"
BAK = os.path.join("logs", "backups", "decycling_pre_r2193b.md")

VII = """(vii) 分量结构（COMPUTATIONALLY_VERIFIED；同门 $12$ 图，$n\\in\\{22,24,26\\}$、$c\\in\\{3,4\\}$）：最大伪森林的分量数 $c(A)\\le6$；多数图呈"一个巨块加 $\\le5$ 个小分量"，但存在反例——$n=26$、$c=3$ 的某图 $N_K=12$ 而连通最大伪森林数 $M^{\\rm conn}_K=0$，故"最大伪森林含单个连通巨块"**为假**，不能作普遍归约装置（本弧审稿原拟的"巨块选择数乘余量选择数"路线据此出局）。连通计数在顶端下一层已指数多：$M^{\\rm conn}_{K-1}\\in[4,2\\,124]$、$M^{\\rm conn}_{K-2}\\in[52,22\\,373]$（$n\\le26$）。熵崖是一步的：$N_{K-1}/N_K\\in[10.9,53.6]$，$\\frac1n\\log(N_{K-1}/N_K)\\in[0.096,0.181]$，即 $\\pi_{K-1}=e^{-\\Theta(n)}$——针尖律的定量形态，也是 $(L)$ 在该坐标下的最简读数。"""

NEWPATH = ("升档路径：(a) 先证 $t_{\\max}=O(1)$（等价于\"最大伪森林的树分量数被孤立点饱和到 $O(1)$ 余量\"，可试 R2147-A(iii) 的三分解加 2-支配计数），"
           "再用 (vii) 的 $c(A)\\le6$ 把 $N_K$ 写成\"$\\le6$ 个连通伪森林的配对计数\"；注意 (vii) 已判死\"单连通巨块\"归约，"
           "故配对计数必须允许 $2$–$6$ 个 $\\Theta(n)$ 级分量的分裂型，不能只数一个巨块。")

OLD_PATH = ("升档路径：先证 $t_{\\max}=O(1)$（等价于\"最大伪森林的树分量数被孤立点饱和到 $O(1)$ 余量\"，可试 R2147-A(iii) 的三分解加 2-支配计数），"
            "再把 $c_{t_{\\max}}$ 写成\"巨块选择数乘余量选择数\"，用 R1746-A 的巨块单射（$8/10$）补齐为真单射后给上界。")


def main():
    s = io.open(DOC, encoding="utf-8", newline="").read()
    L = s.split("\n")

    # locate R2193-A block
    i0 = None
    for i, x in enumerate(L):
        if x.startswith("**R2193-A（"):
            i0 = i
            break
    assert i0 is not None
    # its ledger line is the last line before the blank preceding "## 7"
    i7 = L.index("## 7 严格上界机器")
    ied = None
    for i in range(i7 - 1, i0, -1):
        if L[i].startswith("（Δ行 $+"):
            ied = i
            break
    assert ied is not None and L[ied + 1] == ""
    # insert (vii) before the ledger line, with a blank separator
    L = L[:ied] + VII.split("\n") + [""] + L[ied:]

    # fix the review's upgrade path
    j = None
    for i, x in enumerate(L):
        if x.startswith("R2193 弧审稿（增量"):
            j = i
            break
    assert j is not None
    assert OLD_PATH in L[j], "old path not found"
    L[j] = L[j].replace(OLD_PATH, NEWPATH)

    s2 = "\n".join(L)
    # recompute R2193-A ledger
    i0 = None
    for i, x in enumerate(L):
        if x.startswith("**R2193-A（"):
            i0 = i
            break
    ied = None
    for i in range(i0, len(L)):
        if L[i].startswith("（Δ行 $+"):
            ied = i
            break
    blk = "\n".join(L[i0:ied + 1])
    nl = ied - i0 + 1
    nb = len(blk.encode("utf-8"))
    L[ied] = "（Δ行 $+%d$，ΔB $+%d$）" % (nl, nb)
    s3 = "\n".join(L)

    assert "\r" not in s3
    shutil.copy2(DOC, BAK)
    io.open(DOC, "w", encoding="utf-8", newline="\n").write(s3)
    print("lines %d -> %d, bytes %d -> %d" % (
        s.count("\n"), s3.count("\n"), len(s.encode()), len(s3.encode())))
    print("R2193-A ledger", L[ied])
    print("pipes", sum(1 for x in L if x.lstrip().startswith("|")),
          "dollar even", s3.count("$") % 2 == 0)


if __name__ == "__main__":
    main()
