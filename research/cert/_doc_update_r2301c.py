# -*- coding: utf-8 -*-
"""R2301c: append R2301-A(vi) (all-L Turan certificate, cactus theorem)."""
import io
import os
import shutil

DOC = "随机图去环数.md"
IDX = "research/README.md"
BACK = "logs/backups/decycling_pre_r2301c.md"

V_ADD = (
    r"加权口径（$y_e\equiv t$）需乘 $t^{-2}$，见 R2301-A(vi)；本条为 $y_e\equiv1$ 的无权计数版。"
)

R_VI = (
    r"**R2301-A(vi)（圈块 Turán 型全正证书与仙人掌族平均版 Kahn；PROVED-恒等式加符号门）**："
    r"设 $Z_L(t)=(1+t)^L-t^L$（$L$-圈森林 GF）、$R_L(t)=\frac{L-1}{L}(Z_L')^2-Z_L''Z_L$，则 "
    r"$R_L(t)=L(L-1)t^{L-2}(1+t)^{L-2}\succeq_{\rm coeff}0$ 对一切 $L\ge2$ 成立，且 "
    r"$\sum_{e\ne f}^{\rm ord}Q^{C_L}_{ef}(t)=R_L(t)$。机制：$Z_L'=L[(1+t)^{L-1}-t^{L-1}]$、"
    r"$Z_L''=L(L-1)[(1+t)^{L-2}-t^{L-2}]$，展开后 $(1+t)^{2L-2}-(1+t)^{L-2}(1+t)^L\equiv0$ 与 "
    r"$t^{2L-2}-t^{L-2}t^L\equiv0$ 精确相消，只剩 $(1+t)^{L-2}t^{L-2}[(1+t)-t]^2$。"
    r"加权口径：$\sum_{e\ne f}Q_{ef}(t)=\frac{Z(t)^2}{t^2}\big(\mathbf E_t[m]-\sum_ep_e(t)^2"
    r"-\operatorname{Var}_t(m)\big)$，R2301-A(v) 无权版是 $t=1$ 特例，二者差 $t^{-2}$（无权计数 "
    r"$N_e$ 与加权计数 $Z_{G/e}(t)$ 的口径差）。1-和胶合：$G=B_1\cup_vB_2$ 时跨块边对 "
    r"$Q_{ef}^G\equiv0$（$F=F_1\sqcup F_2$ 边集条件独立），同块对 $Q_{ef}^G=Z_{B_j}^2Q_{ef}^{B_i}$；"
    r"沿块割树归纳得任意仙人掌（块为边或圈）的 $\sum_{e\ne f}Q_{ef}(t)$ 是各圈块 $R_L(t)$ 乘 "
    r"$Z^2$ 权之和，故系数全正、对一切 $t>0$ 非负，等号当且仅当 $G$ 为森林。这是平均版 Kahn 在"
    r"无穷族上的无条件值级定理，带全 $L$ 显式全正系数符号证书。门：`r2301_cactus_v2.py`/JSON"
    r"（$L=3..8$ 圈恒等式残差 $0$、$(3,3),(3,4),(4,5)$ 带权可加性残差 $0$、$(5,6)$ 残差为全正"
    r"多项式且来源待核）、`r2301_turan_closed.py`/JSON（$L=3..15$ 闭式残差 $0$、右端全正系数、"
    r"$3$ 组 $12$ 个跨块对 $Q\equiv0$）。与旧结论关系：逐对 Kahn 在仙人掌上已由 "
    r"R1985-A/R1206-A 覆盖；本条增量是加权口径、全 $L$ 的 Turán 闭式与沿块割树的显式归纳证书，"
    r"为 R2301-A(iv) 框架向 ER 2-核（块割树分解）推广提供骨架；仍非逐对、非 ER，"
    r"不得写成 $(L)$ 的进展。"
)

NET_ADD = (
    r" R2301-A(vi) 另给全 $L$ 显号证书 $R_L=L(L-1)t^{L-2}(1+t)^{L-2}$ 与仙人掌族平均版 Kahn "
    r"的块割树归纳。"
)

REVIEW_ADD = (
    r"R2301 三次审查（增量）：硬伤⑪ R2301-A(vi) 的一般 1-和可加性依赖「同块对带 $Z_{B_j}^2$ 权」"
    r"的代数论证（跨块对 $Q\equiv0$ 已由 $12$ 个精确对验证），但 $(5,6)$ brute 门出现正残差、"
    r"来源未定位，须在扩张到更大块组合前复核 brute 引擎口径；⑫ Turán 闭式对全 $L$ 的证明是"
    r"纯代数恒等式，$L\le15$ 门只是交叉验证，不得把门当证明；⑬ 平均版仍不蕴涵逐对 Kahn，"
    r"仙人掌远非 ER 2-核，不得写成 $(L)$ 的进展；⑭ R2301-A(v) 无权版正确但加权版需 $t^{-2}$，"
    r"引用时须声明 $y_e\equiv1$ 还是 $y_e\equiv t$。升档路径：把块割树归纳推广到 theta 与 "
    r"3-连通核块（每块需各自的 Turán 型全正证书），并把平均版按局部类型分解到逐对。"
    r"改进以通过本审查为准。"
)

IDX_ADD = (
    r"- `cert/r2301_cactus_v2.py` / `r2301_turan_closed.py` — R2301-A(vi)：全 $L$ Turán 型"
    r"显号证书 $L(L-1)t^{L-2}(1+t)^{L-2}$ 与仙人掌族块割树归纳。"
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

    i, l = one(lines, "净结论：全部路线失败有统一根源")
    lines[i] = l + NET_ADD
    i, l = one(lines, "**R2301-A(v)（平均版 Kahn 的三矩恒等式")
    lines[i] = l + V_ADD
    j = i + 1
    assert lines[j].startswith("(Δ行 +2, ΔB +2006)"), lines[j][:60]
    lines.insert(j, R_VI)
    d = j + 1
    i, _ = one(lines, "R2301 二次审查（增量）：")
    lines.insert(i + 1, REVIEW_ADD)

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
    assert len([l for l in lines if l.startswith("**R2301-A(")]) == 6
    with io.open(DOC, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)

    rl = open(IDX, "rb").read().decode("utf-8").split("\n")
    assert not any(x.startswith("- `cert/r2301_cactus_v2.py`") for x in rl)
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
