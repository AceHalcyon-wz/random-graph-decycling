# -*- coding: utf-8 -*-
"""R2331 second increment: eight-term lemma (vi), disjoint-edge closure (vii),
0.0 / 10.5 update, reference-document alignment in 11.6, diff recompute.
"""
import io
import os
import shutil

ROOT = r'D:\Users\15272\Desktop\AI4MATH'
DOC = os.path.join(ROOT, '随机图去环数.md')
BACKUP = os.path.join(ROOT, 'logs', 'backups', '随机图去环数_pre_r2331b.md')

VI = r'''**R2331-A(vi)（因子卷积半群的八项同型引理与 $\mathcal K$ 的瓶颈压缩；PROVED-符号恒等式）**：任取两个基类因子卷积族，写 $v_{\mathcal F}=M_{\mathcal F}z$、$z=(G,a,b,c,w,s)$，$G_{\mathcal F}=gG$、$a_{\mathcal F}=ga+\alpha G$、$b_{\mathcal F}=gb+\beta G$、$c_{\mathcal F}=gc+\gamma G$、$w_{\mathcal F}=gw+\varepsilon G$、$s_{\mathcal F}=gs+Aa+Bb+Cc+DG$。卷积半群恒有 $A=\beta+\gamma$、$B=\alpha+\gamma$、$C=\alpha+\beta$（单因子由 $s'=g_fs+a(\beta_f+\gamma_f)+b(\alpha_f+\gamma_f)+c(\alpha_f+\beta_f)$ 给出，复合按 $A''=g_2A+g(\beta_2+\gamma_2)$ 等逐项归纳；$120$ 组随机族零失配）。把 $18$ 个一般参数代入 $\mathrm{polar}(v_1,v_2)=X_1Y_2+X_2Y_1-n_1Z_2-n_2Z_1$ 并施加三关系后 $Ga,Gb$ 两单项系数恒为 $0$，余下恰八个单项，$$\Lambda=2g_1g_2\succeq_{\rm coeff}0,\qquad B-\Lambda=2(g_1\gamma_2+g_2\gamma_1)\succeq_{\rm coeff}0,$$而 $A=\alpha_1\beta_2+\alpha_1\gamma_2+\alpha_2\beta_1+\alpha_2\gamma_1+\beta_1\gamma_2+\beta_2\gamma_1+2\gamma_1\gamma_2+(g_1\gamma_2+g_2\gamma_1)-(\varepsilon_1g_2+\varepsilon_2g_1+D_1g_2+D_2g_1)$ 有显式闭式。故任一删除--收缩交叉项 $\Xi$（若干 $\mathrm{polar}$ 的正系数带权和）自动满足 $\Lambda_\Xi\succeq0$、$B_\Xi-\Lambda_\Xi\succeq0$；配 R2331-A(ii) 的 $\sum_f\varepsilon_fP_f^2\preceq Gc$ 得 $\Xi\succeq_{\rm coeff}A_\Xi G^2$，把 $\mathcal K$ 的全部困难压缩为单条标量不等式 $A_\Xi\succeq_{\rm coeff}0$，其中 $A_\Xi=\Xi\vert_{F=\varnothing}$ 只依赖星重数、非终端边拓扑与 $t$。门：`polar_general.py`/`eight_term_lemma.py`/`A_xi.py` 与同名 JSON，sympy 1.14 符号零残差、$120$ 组关系零失配、$60$ 组随机族对八项形 $60/60$、$\Lambda$ 与 $B-\Lambda$ 全正 $60/60$；$A$ 单独有 $16/60$ 例带 $1$--$2$ 个负单项，故 $A_\Xi$ 必须由多个 $\mathrm{polar}$ 的正系数和承担，是唯一残余。
'''

VII = r'''**R2331-A(vii)（不相邻边混合项闭合；PROVED-证书）**：对 $h,g$ 不共享端点（四星 $\mu,\nu,\rho,\sigma$），$D_{h,g}$ 的两个 $\mathrm{polar}$ 经 (vi) 给 $\Lambda_D=2\sum g_{i1}g_{i2}\succeq0$ 与 $B_D-\Lambda_D=2\sum(g_{i1}\gamma_{i2}+g_{i2}\gamma_{i1})\succeq0$；$A_D=A(K_1,K_2)+A(L_1,L_2)$ 由 (vi) 的闭式直接展开为 $10\,309$ 个单项、最小系数 $2$、零负项（`A_xi.py`/JSON），与共享端点情形的 $679$ 项全正证书同型。故 $D_{h,g}\succeq_{\rm coeff}0$ 对任意公共基类因子族 $F$ 与两类边拓扑无条件成立，R2329-A(ii) 的双边缘混合项闭合；抽象六聚合量锥上直接展开的 $8\,192$ 个负单项由 (vi) 与 R2331-A(ii) 的逐因子恒等式消去。门：`D_hg_four.py`/`D_four_cert.py` 的抽象展开、`A_xi.py` 的闭式、`extra_topologies.py` 的三类三边拓扑 $44$--$45$ 例独立森林枚举（$C_h,D,E$ 零负例）。
'''

REVIEW_LINE = r'''参考文档对齐（qwen3.8max 调研成果 `openai_math_survey/零余量问题与更高层次问题-formatted.md`，$98$ 行已全文载入）：其元判据「九个已闭合案例全部是更换对象而非更换技巧」在本轮成立——本轮把 $(L)$ 的局部引理对象更换为「因子卷积半群抽象六聚合量上的显式系数证书」，与 §3.3 的 total positivity 内点证书（GHKK theta 基的 Laurent 正系数、LGV 非交叉路径、Burton--Pemantle 传递电流）同源，并给出该机器在本课题的首个可复核实例；§3.2 的元猜想「零熵税局部编码存在当且仅当计数问题有行列式或 Pfaffian 表示」被本课题已证的森林多项式非实稳定与 $\sigma(3)=3.399\times10^{-3}>0$ 判在否定侧，故只作分类判据、不得作为本课题的证明工具；§3.1 的 Kahn 全谱与 §3.4 的 cavity 精确性判据不在 P1a 关键路径。
'''

OLD_V = None  # replaced dynamically below with an exact prefix match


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

    # insert (vi),(vii) immediately before the diff line of R2331-A
    lines = txt.split('\n')
    v_idx = next(i for i, l in enumerate(lines)
                 if l.startswith('**R2331-A(v)'))
    idx = next(i for i in range(v_idx, len(lines))
               if lines[i].startswith('(Δ行 +'))
    assert idx > v_idx and lines[idx-1].startswith('**R2331-A(v)'), \
        'R(v) anchor'
    lines[idx:idx] = VI.rstrip('\n').split('\n') + VII.rstrip('\n').split('\n')
    txt = '\n'.join(lines)
    print('R(vi)(vii) inserted', flush=True)

    old_v_head = ('**R2331-A(v)（残余缺口的精确形式；GAP）**：(iv) 覆盖 $h,g$ 共享端点且 '
                  '$H$ 恰有两条非终端边；不共享端点情形的八项同型性与三张证书、平行非终端边')
    new_v_head = ('**R2331-A(v)（残余缺口的精确形式；GAP）**：(iv) 与 (vii) 覆盖 $H$ 恰有两条非终端边的两类拓扑；'
                  '平行非终端边')
    txt = rep(txt, old_v_head, new_v_head, 'R(v) head')
    txt = rep(txt,
              '均未给纸面证书。$\\mathcal K$ 仍为 `CONDITIONAL`，唯一承重件现为「各阶交叉项的八项分解与 '
              '$B\'-\\Lambda\'\\succeq_{\\rm coeff}0$ 型证书」；P1a 未达成，$(U)$ 未动。',
              '与三阶及以上交叉项的 $A_\\Xi\\succeq_{\\rm coeff}0$ 未给纸面证书。$\\mathcal K$ 仍为 '
              '`CONDITIONAL`，唯一承重件由 (vi) 压缩为「各阶交叉项的 $A_\\Xi\\succeq_{\\rm coeff}0$」；'
              'P1a 未达成，$(U)$ 未动。', 'R(v) tail')

    txt = rep(txt,
              '结论：单边基例由 `OPEN` 升 `PROVED`，共享端点双边缘混合项同步闭合；$\\mathcal K$ 仍 '
              '`CONDITIONAL`，唯一承重件为「不相邻边、平行边与各阶交叉项的八项分解证书」；'
              'P1a 未达成；$(U)$ 未动。',
              '结论：单边基例由 `OPEN` 升 `PROVED`，两类双边缘混合项同步闭合；$\\mathcal K$ 仍 '
              '`CONDITIONAL`，由八项同型引理压缩为单条标量不等式 $A_\\Xi\\succeq_{\\rm coeff}0$'
              '（$\\Xi$ 遍历各阶删除--收缩交叉项，$A_\\Xi=\\Xi\\vert_{F=\\varnothing}$）；'
              'P1a 未达成，$(U)$ 未动。', '0.0 conclusion')
    txt = rep(txt,
              '下一步（唯一）：① 把八项分解证书推广到不相邻非终端边，再攻三阶交叉项 '
              '$E_{h,g,k}$ 与平行边拓扑（两轮内）；② 若①两轮无纸面推进，回 $\\partial\'$ 与紧化边界；',
              '下一步（唯一）：① 按 R2331-A(vi) 的 $A$ 闭式证各阶交叉项的 '
              '$A_\\Xi\\succeq_{\\rm coeff}0$，并补平行非终端边拓扑（两轮内）；'
              '② 若①两轮无纸面推进，回 $\\partial\'$ 与紧化边界；', '0.0 next')
    txt = rep(txt,
              '当前队首（2026-11-06，R2331-A 后）：① 把 R2331-A(iv) 的八项分解证书推广到不相邻'
              '非终端边与三阶及以上交叉项 $E_{h,g,k}$，并补平行非终端边 $h,g$ 的拓扑（两轮内）；',
              '当前队首（2026-11-06，R2331-A 后）：① 按 R2331-A(vi) 的 $A$ 闭式证各阶交叉项的 '
              '$A_\\Xi\\succeq_{\\rm coeff}0$（按非终端边拓扑分层），并补平行非终端边 $h,g$ 的拓扑（两轮内）；',
              '10.5 queue')
    txt = rep(txt,
              '五个失效点（整体 Euler 而非逐壳、保桶塌缩重言、高阶相消载体、秩亏 Schur 余、带内积的局部--整体群）',
              REVIEW_LINE.rstrip('\n') + '\n五个失效点（整体 Euler 而非逐壳、保桶塌缩重言、高阶相消载体、秩亏 Schur 余、带内积的局部--整体群）',
              '11.6 reference alignment')
    dl = txt.count('\n')-before_lines
    db = len(txt.encode('utf-8'))-before_bytes
    old_diff = '(Δ行 +14, ΔB +9829)'
    new_diff = '(Δ行 +%d, ΔB +%d)' % (14+dl, 9829+db)
    txt = rep(txt, old_diff, new_diff, 'diff line')
    with io.open(DOC, 'w', encoding='utf-8', newline='') as f:
        f.write(txt)
    with io.open(DOC, 'r', encoding='utf-8', newline='') as f:
        chk = f.read()
    print('VERIFY lines=%d bytes=%d pipes=%d odd_dollars=%d CR=%d' % (
        chk.count('\n'), len(chk.encode('utf-8')),
        sum(1 for l in chk.split('\n') if '|' in l),
        sum(1 for l in chk.split('\n') if l.count('$') % 2), chk.count('\r')))
    print('FINAL DIFF', new_diff)


if __name__ == '__main__':
    main()
