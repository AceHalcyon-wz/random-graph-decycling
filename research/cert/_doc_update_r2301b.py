# -*- coding: utf-8 -*-
"""R2301b in-round revision: three-moment covariance identity (R2301-A(v))."""
import io
import os
import shutil

DOC = "随机图去环数.md"
IDX = "research/README.md"
BACK = "logs/backups/decycling_pre_r2301b.md"

R_V = (
    r"**R2301-A(v)（平均版 Kahn 的三矩恒等式与方差超可加性；PROVED-恒等式加精确门）**：对任意图与任意"
    r"正权 arboreal gas，$\sum_{e\ne f}^{\rm ord}Q_{ef}=A^2\big(\mathbf E[m]-\sum_ep_e^2"
    r"-\operatorname{Var}(m)\big)=A^2\big(\sum_e\mathrm{Var}(X_e)-\operatorname{Var}(m)\big)$，"
    r"其中 $p_e=N_e/A$、$Q_{ef}=N_eN_f-N_{ef}A=-A^2\mathrm{Cov}(X_e,X_f)$、$m=\vert F\vert$。"
    r"机制：$\sum_{e,f}\mathrm{Cov}(X_e,X_f)=\operatorname{Var}(m)$ 与 "
    r"$\mathrm{Cov}(X_e,X_e)=p_e(1-p_e)$。推论：平均版负相关 $\sum_{e\ne f}Q_{ef}\ge0$ 等价于"
    r"方差超可加性 $\sum_e\mathrm{Var}(X_e)\ge\operatorname{Var}(m)$；且 "
    r"$\operatorname{Var}(m)=\lambda\partial_\lambda\mathbf E[m]$（涨落-耗散）使三矩可由 ER 2-核"
    r"度剖面机器作 $\frac1n\log$ 率估计。该式比 R2300-A(i) 的 G4（只不交对、含 $\mathbf E[D]$ 与共顶点"
    r"双和）更简洁，并与 G4 逐项交叉对撞一致。门：`r2301_cov_identity.py` 与 `r2301_cov_identity.json`，"
    r"$13$ 图（含 $K_6$,Petersen,$K_{3,4}$）恒等式残差与 G4 交叉残差全 $0$（Fraction 精确）。"
    r"与旧结论关系：把 R2301-A(iv) 框架第①步从 G4 简化为三矩式，把 Gupta $\Delta(n)$ 的 "
    r"$-\operatorname{Var}(m)$ 与 R2300-A(i) 的层间方差项统一为同一个量；仍只是平均版，不蕴涵逐对 Kahn。"
)

NET_ADD = (
    r" R2301-A(v) 另给 $\sum_{e\ne f}Q_{ef}=A^2(\sum_e\mathrm{Var}(X_e)-\operatorname{Var}(m))$"
    r"（$13$ 图精确），把平均版归约为方差超可加性。"
)

REVIEW_ADD = (
    r"R2301 二次审查（增量）：硬伤⑩ R2301-A(v) 是协方差恒等式的直接推论（tautology 重述），"
    r"三矩可测不等于可估，平均版为正不蕴涵逐对 Kahn，按局部类型分解到逐对仍是独立 GAP，"
    r"不得写成 $(L)$ 的进展。升档：用涨落-耗散 $\operatorname{Var}(m)=\lambda\partial_\lambda"
    r"\mathbf E[m]$ 与 ER 2-核有效电阻分布算三矩的 $\frac1n\log$ 率，再把平均版按局部弱收敛的"
    r"度类型分解到逐对，并补集中性。改进以通过本审查为准。"
)

IDX_ADD = (
    r"- `cert/r2301_cov_identity.py` — R2301-A(v)：平均版 Kahn 的三矩恒等式 "
    r"$\sum_{e\ne f}Q_{ef}=A^2(\sum_e\mathrm{Var}(X_e)-\operatorname{Var}(m))$ 与 G4 精确对撞。"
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

    # 0.0 net line
    i, l = one(lines, "净结论：全部路线失败有统一根源")
    lines[i] = l + NET_ADD
    # insert (v) after (iv), before the R2301 diff line
    i, _ = one(lines, "**R2301-A(iv)（靶心纠正与值级矩框架")
    j = i + 1
    assert lines[j].startswith("(Δ行 +9, ΔB +6421)"), lines[j][:60]
    lines.insert(j, R_V)
    # update that diff line (now j+1) with new numbers
    d = j + 1
    assert lines[d].startswith("(Δ行 +9, ΔB +6421)"), lines[d][:60]
    # review increment
    i, _ = one(lines, "R2301 弧审稿结论（顶刊审稿人对抗审查，增量）。")
    lines.insert(i + 1, REVIEW_ADD)
    # self-referential diff
    for _ in range(4):
        cand = "\n".join(lines).encode("utf-8")
        s = "(Δ行 %+d, ΔB %+d)" % (len(lines) - nb, len(cand) - baseb)
        lines[d] = s
    text = "\n".join(lines)
    data = text.encode("utf-8")
    final = "(Δ行 %+d, ΔB %+d)" % (len(lines) - nb, len(data) - baseb)
    lines[d] = final
    text = "\n".join(lines)
    data = text.encode("utf-8")
    assert "|" not in text and "\r" not in text and "\t" not in text
    assert data.decode("utf-8") == text
    odd = [(k + 1, l.count("$") % 2) for k, l in enumerate(lines) if l.count("$") % 2]
    assert not odd, odd[:5]
    assert len([l for l in lines if l.startswith("**R2301-A(")]) == 5
    with io.open(DOC, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)

    rl = open(IDX, "rb").read().decode("utf-8").split("\n")
    assert not any(x.startswith("- `cert/r2301_cov_identity.py`") for x in rl)
    pos = len(rl) - 1
    while pos > 0 and rl[pos - 1] == "":
        pos -= 1
    rl.insert(pos, IDX_ADD)
    with io.open(IDX, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(rl))
    print("DIFF", final, "lines", nb, "->", len(lines),
          "bytes", baseb, "->", len(data))


if __name__ == "__main__":
    main()
