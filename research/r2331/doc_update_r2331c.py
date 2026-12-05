# -*- coding: utf-8 -*-
"""R2331 third increment: R2331-A(viii) (pure-star MTP bottleneck), 0.0/10.5
update, second adversarial review in 11.6, diff recompute, doc_guard.
"""
import io
import os
import shutil

ROOT = r'D:\Users\15272\Desktop\AI4MATH'
DOC = os.path.join(ROOT, '随机图去环数.md')
BACKUP = os.path.join(ROOT, 'logs', 'backups', '随机图去环数_pre_r2331c.md')

VIII = r'''**R2331-A(viii)（瓶颈的精确形式与纯星图多元全正门；COMPUTATIONALLY_VERIFIED 加路线判决）**：由 (vi)，$\mathcal K$ 等价于「对任意非终端边集与任意阶交叉项 $\Xi$，$A_\Xi=\Xi\vert_{F=\varnothing}\succeq_{\rm coeff}0$」。给每条非终端边独立变量 $x_i$、每条终端边权 $t$，则 $A_\Xi$ 是 $T_{\rm c}(H_{\rm pure};\mathbf x,t)$ 的 $\mathbf x$-系数的非负整数线性组合；故若纯星图（$F=\varnothing$，非终端点只连三终端）上的多元全正性 $\mathrm{MTP}_{\rm star}:\ T_{\rm c}\in\mathbb N[\mathbf x,t]$ 成立，则全部 $A_\Xi\succeq0$，由 (vi) 得 $\Xi\succeq0$ 对任意 $F$，由 R2329-A(i) 边数归纳得 $C_h\succeq0$，由 R2328-A(iii) 得 $\mathcal K$，P1a 只剩 $(U)$。门：`pure_star_mtp.py`/`pure_star_mtp2.py` 与同名 JSON，全 $2^m$ 森林子集枚举在 $265+280=545$ 例（$n_{nt}\le5$、重数 $\le3$、非终端子图含环与三角形、边数 $\le15$）上 $T_{\rm c}$ 的每个 $(\mathbf x,t)$ 系数全非负，零负例；`extra_topologies.py` 的三类三边拓扑 $C_h,D,E$ 零负例。诚实项：$\mathrm{MTP}_{\rm star}$ 只有有限门，未给证明；不得把门读作 $\mathcal K$ 已闭合，也不得把 $A_\Xi$ 归约读作循环（$A_\Xi$ 有 (vi) 的显式闭式，是独立可判定的标量不等式）。
'''

REVIEW2 = r'''R2331 二次审查（八项同型引理与瓶颈压缩，顶刊审稿人对抗审查，增量）。档次：把 $\mathcal K$ 从「任意 $F$、任意阶的注入或 SOS」压缩为单条纯星图多元全正性 $\mathrm{MTP}_{\rm star}$，并给出因子卷积半群的三条关系与 $\Lambda,B-\Lambda$ 的闭式，属路线突破级增量；若 $\mathrm{MTP}_{\rm star}$ 获证则 $(L)$ 半边闭合、P1a 只剩 $(U)$，可升 Q1，当前 P1a 未解、期刊档次不变（二区）。硬伤清单：① (vi) 的三条关系 $A=\beta+\gamma$ 等虽有归纳骨架，正文只写单因子与复合一行，须把复合归纳完整写出并声明 $\varepsilon,D$ 的递推；② $\mathrm{MTP}_{\rm star}$ 的 $545$ 例是有限门，不得写成定理；③ $A_\Xi\succeq0$ 归约依赖「交叉项 $\Xi$ 是若干 $\mathrm{polar}$ 的正系数带权和」，该分解须对任意非终端边拓扑逐一验证，平行边情形 $h$ 收缩后变自环尚未处理；④ 八项引理的 $60$ 例与三条关系的 $120$ 例均属实现级交叉验证，符号证明已在 `polar_general.py` 给出，但 $D$ 的 $G$ 项在多因子下的闭式未写出；⑤ (vii) 的 disjoint 证书由 $A$ 闭式而非抽象展开直接给出，须声明其 $10\,309$ 项与 `D_hg_four.py` 的 $44\,485$ 项抽象展开不是同一对象；⑥ 参考文档 §3.2 的元猜想落在本课题否定侧，不得当作证明工具。升档路径：① 证 $\mathrm{MTP}_{\rm star}$（优先尝试 LGV 非交叉路径与 GHKK theta 基的移植）；② 补平行边与多因子 $D$ 闭式；③ 若①两轮无进展，回 $\partial'$ 与紧化边界。改进以通过本审查为准，不以数值吻合或与证书一致为准。
'''


def rep(s, old, new, label):
    n = s.count(old)
    assert n == 1, '%s: %d occurrences' % (label, n)
    print(label, 'OK', flush=True)
    return s.replace(old, new, 1)


def main():
    shutil.copy2(DOC, BACKUP)
    with io.open(DOC, 'r', encoding='utf-8', newline='') as f:
        txt = f.read()
    before_lines, before_bytes = txt.count('\n'), len(txt.encode('utf-8'))

    lines = txt.split('\n')
    vii_idx = next(i for i, l in enumerate(lines)
                   if l.startswith('**R2331-A(vii)'))
    diff_idx = next(i for i in range(vii_idx, len(lines))
                    if lines[i].startswith('(Δ行 +'))
    assert lines[diff_idx-1].startswith('**R2331-A(vii)'), 'anchor'
    lines[diff_idx:diff_idx] = VIII.rstrip('\n').split('\n')
    txt = '\n'.join(lines)
    print('R(viii) inserted', flush=True)

    txt = rep(txt,
              '结论：单边基例由 `OPEN` 升 `PROVED`，两类双边缘混合项同步闭合；$\\mathcal K$ 仍 '
              '`CONDITIONAL`，由八项同型引理压缩为单条标量不等式 $A_\\Xi\\succeq_{\\rm coeff}0$'
              '（$\\Xi$ 遍历各阶删除--收缩交叉项，$A_\\Xi=\\Xi\\vert_{F=\\varnothing}$）；'
              'P1a 未达成，$(U)$ 未动。',
              '结论：单边基例由 `OPEN` 升 `PROVED`，两类双边缘混合项同步闭合；$\\mathcal K$ 仍 '
              '`CONDITIONAL`，由八项同型引理压缩为纯星图多元全正性 $\\mathrm{MTP}_{\\rm star}$'
              '（$545$ 例精确门零负例，未证）；P1a 未达成，$(U)$ 未动。', '0.0 conclusion')
    txt = rep(txt,
              '下一步（唯一）：① 按 R2331-A(vi) 的 $A$ 闭式证各阶交叉项的 '
              '$A_\\Xi\\succeq_{\\rm coeff}0$，并补平行非终端边拓扑（两轮内）；'
              '② 若①两轮无纸面推进，回 $\\partial\'$ 与紧化边界；',
              '下一步（唯一）：① 证 $\\mathrm{MTP}_{\\rm star}$（优先 LGV 非交叉路径与 GHKK theta 基移植），'
              '并补平行非终端边拓扑（两轮内）；② 若①两轮无纸面推进，回 $\\partial\'$ 与紧化边界；',
              '0.0 next')
    txt = rep(txt,
              '当前队首（2026-11-06，R2331-A 后）：① 按 R2331-A(vi) 的 $A$ 闭式证各阶交叉项的 '
              '$A_\\Xi\\succeq_{\\rm coeff}0$（按非终端边拓扑分层），并补平行非终端边 $h,g$ 的拓扑（两轮内）；',
              '当前队首（2026-11-06，R2331-A 后）：① 证 $\\mathrm{MTP}_{\\rm star}$（按非终端边拓扑分层，'
              '优先 LGV 与 GHKK 移植），并补平行非终端边 $h,g$ 的拓扑（两轮内）；',
              '10.5 queue')
    txt = rep(txt,
              '参考文档对齐（qwen3.8max 调研成果',
              REVIEW2.rstrip('\n') + '\n参考文档对齐（qwen3.8max 调研成果',
              '11.6 second review')
    dl = txt.count('\n')-before_lines
    db = len(txt.encode('utf-8'))-before_bytes
    old_diff = '(Δ行 +17, ΔB +13931)'
    tmp = '(Δ行 +%d, ΔB +%d)' % (17+dl, 13931+db)
    txt = rep(txt, old_diff, tmp, 'diff line (temp)')
    # exact final diff: replacement of the diff token has the same digit width
    final_lines = txt.count('\n')
    final_bytes = len(txt.encode('utf-8'))
    final = '(Δ行 +%d, ΔB +%d)' % (final_lines-2487, final_bytes-806345)
    if final != tmp:
        txt = rep(txt, tmp, final, 'diff line (final)')
    with io.open(DOC, 'w', encoding='utf-8', newline='') as f:
        f.write(txt)
    with io.open(DOC, 'r', encoding='utf-8', newline='') as f:
        chk = f.read()
    print('VERIFY lines=%d bytes=%d pipes=%d odd_dollars=%d CR=%d' % (
        chk.count('\n'), len(chk.encode('utf-8')),
        sum(1 for l in chk.split('\n') if '|' in l),
        sum(1 for l in chk.split('\n') if l.count('$') % 2), chk.count('\r')))
    print('FINAL DIFF', final)


if __name__ == '__main__':
    main()
