# -*- coding: utf-8 -*-
"""R2300b in-round revision: F_2 parity obstruction + scope corrections."""
import io
import os
import shutil

DOC = "随机图去环数.md"
BACK = "logs/backups/decycling_pre_r2300b.md"
PLACE = "(__DL5__,__DB5__)"

IV_TAIL = (
    r"R2300-A(iv) 的 6/6 证书是放宽模型的 SOS，仍给 $\Delta\ge0$ 与 Kahn 值级，不等于严格 Wagner 形式。"
)
IV_ADD = (
    r"模型口径：本轮把符号按每个 $(S,A)$ 独立赋值，比 Wagner 原始 $c(S,C)$（按圈 $C$ 索引）更宽松；"
    r"所得仍是 $\sum_Sy_SQ_S^2$ 型显号 SOS，故仍严格给出 $\Delta\ge0$ 与 Kahn 值级，"
    r"但不等于原始 $c(S,C)$ 形式，不得据此宣称证明 Wagner 猜想。"
)

R_VII = (
    r"**R2300-A(vii)（Wagner 符号系统的 $\mathbb F_2$ 奇偶障碍；PROVED-有限精确反例加双引擎门）**："
    r"写 $c_i=(-1)^{b_i}$、$b_i\in\mathbb F_2$，则每个指数 $\alpha$ 给线性约束 "
    r"$\sum_{(i,j)\in P_\alpha}(b_i+b_j)\equiv n_1(\alpha)\pmod2$，"
    r"$n_1(\alpha)=\frac12\big(\vert P_\alpha\vert-\frac{R_\alpha}{2}\big)$、"
    r"$R_\alpha=\Delta_\alpha-\#\{\text{对角项}\}$；其相容性是符号存在的可判定必要条件，"
    r"另需 (C1) 的 $R_\alpha$ 为偶与 $0\le n_1\le\vert P_\alpha\vert$。"
    r"门：`r2300_f2_system.py` 与 `r2300_f2_system.json` 在 $8$ 图 $48$ 边对上 (C1) $48/48$、"
    r"(C2) $47/48$；唯一不相容为 $Q_3$ 的不交边对 $(e,f)=(0,5)$（$\Delta$ $7167$ 项含 $750$ 负项、"
    r"$191$ 个 $S$ 组、$1120$ 自旋），矛盾行 $(0,1)$。`r2300_q3_single.py` 与 `r2300_q3_single.json` "
    r"用双独立 $\Delta$ 引擎（全图 Rayleigh 枚举与六类分解）逐项一致、双独立分组实现（DSU 与秩法）"
    r"$S$ 与成员逐项一致，两种组合均报 GF(2) 不相容，Ising 目标 $1872$ 非零。"
    r"判读：这不是「符号难找」而是该分组模型下符号不存在（跨项相消的 $\mathbb F_2$ 守恒律矛盾），"
    r"是统一系统性问题的又一实例；与 Erickson arXiv:1008.3660 中「cube 满足 Wagner 猜想」的私人通信"
    r"陈述冲突，须先排除 $\mathcal A(S)$ 定义口径偏差（$S$ 是否允许含非圈边、$c$ 按 $(S,C)$ 还是 "
    r"$(S,A)$、是否允许额外单项乘子），不得据此宣称证伪 Wagner 猜想。"
    r"后果：R2300-A(vi) 的主靶必须先内化或排除该奇偶障碍。"
)

NEW_LATEST = (
    r"最新 R = R2300-A（含 (vii) 修订）。**主靶重定标与障碍**：Wagner 原始 SOS 坐标在 "
    r"$6$ 个非 SP / 三连通核上解出放宽模型的显式 $\pm1$ 符号证书（$6/6$ 零目标、sympy 独立 $6/6$、"
    r"独立 $\Delta$ 引擎 $7$ 图 $55$ 边对零失败），但 R2300-A(vii) 在 $Q_3$ 一对上给出 $\mathbb F_2$ "
    r"奇偶障碍（双引擎双分组一致，该分组模型下符号不存在）。主靶改为「先内化或排除该奇偶障碍，"
    r"再证符号存在性或递归规则」；R2281-D 已降级，R2300-A(iv) 的 Wagner 原始形式口径已澄清。"
)

NEW_NET = (
    r"净结论：全部路线失败/违例有统一根源——层混合方差项与跨项相消的守恒律未被逐层逐项方法承担："
    r"全协方差分解（$12$ 图 $602$ 边对精确，层间项 $\ge0$、层内项 $\le0$）与 Gupta $\Delta(n)$ 的 "
    r"$-\operatorname{Var}(m)$、R2300-A(vii) 的 $\mathbb F_2$ 守恒律矛盾是同一对象的三个面。"
    r"$(L)$ 侧得精确熵恒等式 $\log N_K=\big[\log\binom nK+K\log\bar\pi\big]-\mathcal D$"
    r"（$\mathcal D\ge0$ 为 profile 散度，$30$ 例精确验证），把 GAP-42 归约为单矩 $\bar\pi$ 加显号散度。"
    r"Wagner 符号障碍未解，$(U)$ 仍未动。"
)

NEW_NEXT = (
    r"下一动作（唯一化，R2300-A(vii)）：① 排除或内化 $Q_3$ 的 $\mathbb F_2$ 奇偶障碍"
    r"（定向重扫 Wagner Definition 2.1 的 $\mathcal A(S)$ 与 $c(S,C)$ 口径，给出修正分组或证明其为"
    r"口径伪影），再证符号存在性 / 二和递归规则；② 用 ER 2-核度剖面 Poisson 与 $\operatorname{Var}(\tau)$ "
    r"给 $\bar\pi$ 与 $\mathcal D$ 的有效双侧估计；③ 层间项用 $\operatorname{Var}(m)$ 显式上界、"
    r"层内项用固定分量数 p-NC。两轮无实质推进则把筹码移到 $\delta_{\rm H}\le C$。"
    r"并行靶不变：$3$-连通核 $Q(v)\succeq0$、$(U)$ 顶层计数比、fluid–Bethe 偏差 $0.041\theta_{RS}$。"
)

QUEUE_OLD_PREFIX = "当前队首（2026-11-05，R2300-A 重定标后）："
QUEUE = (
    r"当前队首（2026-11-05，R2300-A(vii) 修订后）：① 排除或内化 $Q_3$ 的 GF(2) 奇偶障碍并核对 "
    r"Wagner 原始 $\mathcal A(S)$ 口径，再证符号存在性 / 二和递归规则；② 用 ER 2-核度剖面 Poisson 与 "
    r"$\operatorname{Var}(\tau)$ 给 $\bar\pi$ 与 $\mathcal D$ 的有效双侧估计；③ 层间项的 "
    r"$\operatorname{Var}(m)$ 上界与层内项的固定分量数 p-NC。三项两轮无实质推进则全部筹码移到 "
    r"$\delta_{\rm H}\le C$ 的结构证明。历史分层路线保留如下，不再作为主攻。"
)

REVIEW_ADD = (
    r"R2300 二次审查（对抗，增量）：硬伤⑥ R2300-A(vii) 的 GF(2) 障碍与 Erickson 的 cube 陈述冲突，"
    r"最大嫌疑是 $\mathcal A(S)$ 定义口径（$S$ 范围、$c$ 的索引、额外乘子），在定向重扫 Wagner "
    r"Definition 2.1 与私人通信原文之前不得写成反例；⑦ R2300-A(iv) 的符号按 $(S,A)$ 独立赋值，"
    r"比 Wagner 原始 $c(S,C)$ 宽松，故 $6/6$ 证书是放宽模型的 SOS（仍给 $\Delta\ge0$ 与 Kahn 值级），"
    r"不等于严格 Wagner 形式，(iv) 表述已在同轮修正；⑧ (C2) 只是必要条件，相容不蕴涵符号存在，"
    r"(C1) 的整数性亦须逐例核；⑨ F2 门因时限停在 $8$ 图，Petersen/$K_{3,4}$/$W_4$ 未覆盖，不作外推。"
    r"升档路径改为：先解决 $\mathbb F_2$ 守恒律（给出修正后的分组或证明其为口径伪影），再谈符号存在性。"
    r"改进以通过本审查为准，不以「与证书一致」为准。"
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

    # 0.0
    for pre, new in (("最新 R = R2300-A。", NEW_LATEST),
                     ("净结论：全部路线失败/违例", NEW_NET),
                     ("下一动作（唯一化，R2300-A(vi)）：", NEW_NEXT)):
        i, _ = one(lines, pre)
        lines[i] = new

    # R2300-A(iv) scope correction
    i, l = one(lines, "**R2300-A(iv)（Wagner 原始坐标")
    assert l.endswith("R2281-A 的自由五计数环判死不受影响。") or "R2281-A 的自由五计数环判死不受影响。" in l
    lines[i] = l + IV_ADD
    # insert R2300-A(vii) after (vi), before the R2300 diff line
    i, _ = one(lines, "**R2300-A(vi)（战略重定标）")
    lines.insert(i + 1, R_VII)
    # locate R2300 diff line (the one after (vi)); mark it as this round's diff
    j = i + 2
    assert lines[j].startswith("(Δ行 +11, ΔB +8621)"), lines[j][:60]
    lines[j] = PLACE

    # queue head
    i, _ = one(lines, QUEUE_OLD_PREFIX)
    lines[i] = QUEUE
    # review increment
    i, _ = one(lines, "R2300 弧审稿结论（顶刊审稿人对抗审查，增量）。")
    lines.insert(i + 1, REVIEW_ADD)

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
    assert not odd, odd[:5]
    assert len([l for l in lines if l.startswith("**R2300-A(")]) == 7
    assert PLACE not in text
    with io.open(DOC, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)
    print("DIFF", final, "lines", nb, "->", len(lines),
          "bytes", baseb, "->", len(data))


if __name__ == "__main__":
    main()
