# -*- coding: utf-8 -*-
"""R2331 fourth increment: explicit algebraic reduction of MTP_star (ix),
width-2 injection no-go (x), encoding-bug correction in 11.2, review note,
0.0 / 10.5 wording, diff recompute, doc_guard.
"""
import io
import os
import shutil

ROOT = r'D:\Users\15272\Desktop\AI4MATH'
DOC = os.path.join(ROOT, '随机图去环数.md')
BACKUP = os.path.join(ROOT, 'logs', 'backups', '随机图去环数_pre_r2331d.md')

IX = r'''**R2331-A(ix)（$\mathrm{MTP}_{\rm star}$ 的显式代数归约与编码口径修正；PROVED-恒等式加精确门）**：设 $\alpha\in\{0,1,2\}^{\vert U\vert}$、$S_2=\{e:\alpha_e=2\}$、$S_1=\{e:\alpha_e=1\}$；对划分 $T_F\sqcup T_G=S_1$ 记 $F_U=S_2\cup T_F$、$G_U=S_2\cup T_G$，两者须为 $U$ 的森林。由 $\mathrm{polar}$ 的双线性，$\sum_{T_F}\mathrm{polar}(v(F_U),v(G_U))=2[x^\alpha](Z_AZ_B-nZ)$，配 (vi) 的 $A$ 闭式得$$[x^\alpha]T_{\rm c}=\tfrac12\sum_{T_F\sqcup T_G=S_1}A(F_U,G_U),$$$$A=\alpha_1\beta_2+\alpha_1\gamma_2+\alpha_2\beta_1+\alpha_2\gamma_1+\beta_1\gamma_2+\beta_2\gamma_1+2\gamma_1\gamma_2+(g_1\gamma_2+g_2\gamma_1)-(\varepsilon_1g_2+\varepsilon_2g_1+D_1g_2+D_2g_1),$$只依赖两族聚合量 $(g,\alpha,\beta,\gamma,\varepsilon,D)$；故 $\mathrm{MTP}_{\rm star}$ 归约为「所有 $\alpha$ 与所有 $U$ 上该有限显式和 $\succeq_{\rm coeff}0$」，且未出现的 $U$-边可删、共有的 $U$-边可收缩。门：`verify_A_sum.py`/JSON 用显式 $2^m$ 森林枚举与 $A$ 闭式在 path2 与 triangle3 的全部 $36$ 个 $\alpha$ 上零残差；`A_sum_symbolic.py`/JSON 对 $3$ 个非终端点、$U$ 为路径或三角形、重数为符号的全部 $\alpha$ 给 $\sum A$ 系数全正（$81$--$1498$ 项，min $\ge2$），其中 $\alpha_e\equiv2$ 给闭式 $2t^2M_0M_2(1+M_0t)(1+M_2t)$。口径修正：`pure_star_mtp.py` 首版把 $x$-指数按位或，会把「同一 $U$-边在两个森林同时出现」的指数 $2$ 压成 $1$；已改三进制逐边指数编码并重跑 $265+280=545$ 例，零负例结论不变。本条不证明 $\mathrm{MTP}_{\rm star}$，只把靶心化为有闭式的有限代数和。
'''

X = r'''**R2331-A(x)（宽 2 注入不充分；COMPUTATIONALLY_VERIFIED-no-go）**：对 $(1,5)$ 坏对到好对的保 $\mu$ 桶级注入，单边移动族（恒等、转置、单边 $F\to G$ 或 $G\to F$）在纯星图 $39$ 例 $243\,346$ 个坏对上覆盖 $243\,310$，两步复合移动全部修复；但在更密更大的 $16$ 例 $1\,772\,000$ 个坏对上宽 1 缺 $3\,020$、宽 2 仍缺 $274$（最大单桶缺陷 $252$）。故「宽 2 充分性」为假，注入证书族必须含宽度随 $U$ 增长的移动或改用 (ix) 的代数证书；与 R2138-C 的整路搬移障碍同型。门：`star_injection.py`/`star_injection2.py`/`star_injection3.py` 与同名 JSON。
'''

RETRACTION = ('勘误（R2331-A(viii)/(ix)）：`pure_star_mtp.py` 首版以按位或合并 $x$-指数，'
              '把同一非终端边在两个森林同时出现的指数 $2$ 压成 $1$，门口径不成立；'
              '已改逐边三进制指数编码并全量重跑（$545$ 例零负例），`factorize_Tc.py` 的 '
              '$x$ 索引同步修正。`A_sum_symbolic.py` 的符号结果与 `verify_A_sum.py` 的 '
              '$36/36$ 对撞不依赖该引擎，结论不受影响。\n')

REVIEW = ('R2331 三次审查（显式代数归约与注入边界，顶刊审稿人对抗审查，增量）。'
          '档次：把 $\\mathrm{MTP}_{\\rm star}$ 从「组合注入」压缩为有闭式的有限代数和 '
          '$\\tfrac12\\sum A\\succeq_{\\rm coeff}0$，并给出 $36/36$ 独立对撞与符号级 '
          '$3$ 顶点全 $\\alpha$ 全正，属瓶颈再收窄级增量；P1a 未解，期刊档次不变（二区）。'
          '硬伤清单：① (ix) 的 $\\tfrac12$ 因子来自 $\\mathrm{polar}$ 双线性，须在正文写出'
          '「同一个 $\\beta+\\gamma=\\alpha$ 被计两次」的一行证明，不得只引对撞；'
          '② $A$ 闭式中的 $D$（多因子 $s\'$ 的 $G$ 项）只给递推未给闭式，'
          '推广到任意 $U$ 前须补 $D=\\sum_{B\\ne B\'}[\\ldots]\\prod_{h\\ne B,B\'}g_h$ 的一般式；'
          '③ 符号级全正只在 $3$ 个非终端点、两种 $U$ 拓扑验证，禁止外推到任意 $n$；'
          '④ 宽 2 注入的 $274$ 个缺陷是匹配容量读数，须排除移动族口径不足（D-348）；'
          '⑤ (viii) 的 $545$ 例门在修正编码后结论不变，但修正前后的项数不可混用。'
          '升档路径：① 证 $\\sum A\\succeq0$ 的归纳递推（优先用因子卷积下 $A$ 的变换律）；'
          '② 把符号级推广到 $4$ 个非终端点与含环 $U$；③ 二者失败则回 $\\partial\'$ 与紧化边界。'
          '改进以通过本审查为准，不以数值吻合或与证书一致为准。\n')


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
    viii_idx = next(i for i, l in enumerate(lines)
                    if l.startswith('**R2331-A(viii)'))
    diff_idx = next(i for i in range(viii_idx, len(lines))
                    if lines[i].startswith('(Δ行 +'))
    assert lines[diff_idx-1].startswith('**R2331-A(viii)'), 'anchor'
    lines[diff_idx:diff_idx] = (IX.rstrip('\n').split('\n')
                                + X.rstrip('\n').split('\n'))
    txt = '\n'.join(lines)
    print('R(ix)(x) inserted', flush=True)

    txt = rep(txt,
              '其中 $A_\\Xi=\\Xi\\vert_{F=\\varnothing}$ 只依赖星重数、非终端边拓扑与 $t$。',
              '其中 $A_\\Xi=\\Xi\\vert_{F=\\varnothing}$ 只依赖星重数、非终端边拓扑与 $t$；'
              '(ix) 把它写成 $\\tfrac12\\sum A$ 的有限显式代数和。', 'R(vi) pointer')
    txt = rep(txt,
              '$\\mathrm{MTP}_{\\rm star}$（$545$ 例精确门零负例，未证）；P1a 未达成，$(U)$ 未动。',
              '$\\mathrm{MTP}_{\\rm star}$，再压缩为 $\\tfrac12\\sum A\\succeq_{\\rm coeff}0$'
              '（$545$ 例门、$36/36$ 独立对撞、$3$ 顶点符号级全正，未证）；'
              'P1a 未达成，$(U)$ 未动。', '0.0 conclusion')
    txt = rep(txt,
              '下一步（唯一）：① 证 $\\mathrm{MTP}_{\\rm star}$（优先 LGV 非交叉路径与 GHKK theta 基移植），'
              '并补平行非终端边拓扑（两轮内）；',
              '下一步（唯一）：① 按 (ix) 的 $A$ 闭式证 $\\sum A\\succeq_{\\rm coeff}0$ 的归纳递推，'
              '并推广到 $4$ 个非终端点；② 补平行非终端边拓扑（两轮内）；', '0.0 next')
    txt = rep(txt,
              '当前队首（2026-11-06，R2331-A 后）：① 证 $\\mathrm{MTP}_{\\rm star}$（按非终端边拓扑分层，'
              '优先 LGV 与 GHKK 移植），并补平行非终端边 $h,g$ 的拓扑（两轮内）；',
              '当前队首（2026-11-06，R2331-A 后）：① 按 (ix) 的 $A$ 闭式证 '
              '$\\sum A\\succeq_{\\rm coeff}0$ 的归纳递推并推广到 $n_{nt}=4$（两轮内）；'
              '② 补平行非终端边 $h,g$ 的拓扑；', '10.5 queue')
    txt = rep(txt,
              '撤回（R2331-A）：R2330-A(v) 与 §0.0 的「单边基例仍为 `OPEN`」作废，',
              RETRACTION + '撤回（R2331-A）：R2330-A(v) 与 §0.0 的「单边基例仍为 `OPEN`」作废，',
              '11.2 correction')
    txt = rep(txt,
              '参考文档对齐（qwen3.8max 调研成果',
              REVIEW + '参考文档对齐（qwen3.8max 调研成果', '11.6 third review')
    dl = txt.count('\n')-before_lines
    db = len(txt.encode('utf-8'))-before_bytes
    old_diff = '(Δ行 +19, ΔB +16935)'
    tmp = '(Δ行 +%d, ΔB +%d)' % (19+dl, 16935+db)
    txt = rep(txt, old_diff, tmp, 'diff line (temp)')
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
