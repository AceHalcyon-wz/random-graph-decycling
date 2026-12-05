# -*- coding: utf-8 -*-
"""R2331 seventh increment: (xiv) generating-function level unified
bottleneck, exact factorisation, proved base case, 3^k gates; 0.0/10.5;
review note; diff; doc_guard.
"""
import io
import os
import shutil

ROOT = r'D:\Users\15272\Desktop\AI4MATH'
DOC = os.path.join(ROOT, '随机图去环数.md')
BACKUP = os.path.join(ROOT, 'logs', 'backups', '随机图去环数_pre_r2331g.md')

XIV = r'''**R2331-A(xiv)（生成函数级的统一瓶颈；PROVED-恒等式加精确门）**：记 $\mathcal A(z)=\sum_{F}z^F\alpha(F)$，$\mathcal B(z),\mathcal G(z),\mathcal C(z),\mathcal E(z),\mathcal D(z)$ 同为 $\beta,\gamma,g,\varepsilon,D$ 按 $U$-森林的生成函数，$z^F=\prod_{e\in F}z_e$。由 $\mathrm{polar}$ 双线性，(ix) 的全部 $\alpha$ 统一写为$$[x^\alpha]T_{\rm c}=\tfrac12[z^\alpha]\mathcal B_{\rm gen}(z),\qquad\mathcal B_{\rm gen}=2\big[(\mathcal A+\mathcal G)(\mathcal B+\mathcal G)+\mathcal C(\mathcal G-\mathcal E-\mathcal D)\big],$$其中 $\mathcal A\mathcal B+\mathcal A\mathcal G+\mathcal B\mathcal G+\mathcal G^2=(\mathcal A+\mathcal G)(\mathcal B+\mathcal G)$ 是精确因式分解。基例 $U=\varnothing$（单因子族，$D=0$）给 $\mathcal B_{\rm gen}/2=\gamma^2+(g\gamma-\varepsilon)\succeq_{\rm coeff}0$，由 R2331-A(ii) 的 H4 无条件得证。门：`genfunc_positivity.py`/JSON 对 $U=P_k$（$k=1..4$、共享符号重数）验证 $\mathcal B_{\rm gen}$ 的全部 $3/9/27/81$ 个 $z$-系数逐系数全正（零负例），与 (xiii) 的 $\alpha_e\equiv1$ 读数、(ix) 的 $36/36$ 归约对撞一致。故 $\mathrm{MTP}_{\rm star}$ 的最终形式等价于 $\mathcal B_{\rm gen}\in\mathbb N[z,m,t]$，其唯一负结构是 $\mathcal C(\mathcal E+\mathcal D)$；(O1)(O2) 由此压缩为单条生成函数恒等式。
'''

REVIEW = ('R2331 六次审查（生成函数统一瓶颈，顶刊审稿人对抗审查，增量）。'
          '档次：把 $\\mathcal K$ 的全部残余写成单条生成函数恒等式 '
          '$\\mathcal B_{\\rm gen}\\in\\mathbb N[z,m,t]$，给出精确因式分解与由 H4 无条件得证的基例，'
          '属路线收口级增量；P1a 未解，期刊档次不变（二区）。'
          '硬伤清单：① $3^k$ 系数全正只在 $k\\le4$ 与共享重数验证，禁止写成定理；'
          '② $\\mathcal G-\\mathcal E-\\mathcal D$ 单项可负（单因子给 $M_0M_2t^2(1-M_1t)$），'
          '全正性必须来自 $(\\mathcal A+\\mathcal G)(\\mathcal B+\\mathcal G)$ 的整体补偿；'
          '③ 生成函数是「按 $U$-森林分拆」的形式和，未给任意 $U$ 的闭式或转移矩阵；'
          '④ 独立重数的符号推广仍未完成；⑤ 基例 $U=\\varnothing$ 的已证部分不得外推为一般证明。'
          '升档路径：① 用树形 DP 转移矩阵给 $\\mathcal A,\\mathcal B,\\ldots$ 的闭式并证 '
          '$\\mathcal C(\\mathcal E+\\mathcal D)\\preceq(\\mathcal A+\\mathcal G)(\\mathcal B+\\mathcal G)+\\mathcal C\\mathcal G$；'
          '② 用 Kronecker 替换完成独立重数推广；③ 二者失败则回 $\\partial\'$ 与紧化边界。'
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
    xiii_idx = next(i for i, l in enumerate(lines)
                    if l.startswith('**R2331-A(xiii)'))
    diff_idx = next(i for i in range(xiii_idx, len(lines))
                    if lines[i].startswith('(Δ行 +'))
    assert lines[diff_idx-1].startswith('**R2331-A(xiii)'), 'anchor'
    lines[diff_idx:diff_idx] = XIV.rstrip('\n').split('\n')
    txt = '\n'.join(lines)
    print('R(xiv) inserted', flush=True)

    txt = rep(txt,
              '$\\tfrac12\\sum A\\succeq_{\\rm coeff}0$（$545$ 例门、$36/36$ 归约对撞、'
              '$P_k$ 符号级 $k\\le6$ 全正、变换律已证、低阶递推已排除，'
              '剩余为变系数生成函数的整体相消）；P1a 未达成，$(U)$ 未动。',
              '$\\mathcal B_{\\rm gen}\\in\\mathbb N[z,m,t]$（(xiv) 的精确因式分解、'
              '单因子基例由 H4 无条件得证、$3^k$ 系数门 $k\\le4$ 零负例）；'
              'P1a 未达成，$(U)$ 未动。', '0.0 conclusion')
    txt = rep(txt,
              '下一步（唯一）：① 构造含 $t$ 的变系数生成函数分母（树形 DP 转移矩阵）'
              '并用 Kronecker 替换或 python-flint 完成独立重数符号推广（两轮内）；'
              '② 补平行非终端边拓扑；',
              '下一步（唯一）：① 用树形 DP 转移矩阵证 '
              '$\\mathcal C(\\mathcal E+\\mathcal D)\\preceq(\\mathcal A+\\mathcal G)(\\mathcal B+\\mathcal G)+\\mathcal C\\mathcal G$'
              '（两轮内）；② 补平行非终端边拓扑；', '0.0 next')
    txt = rep(txt,
              '当前队首（2026-11-06，R2331-A 后）：① 构造含 $t$ 的变系数生成函数分母'
              '（树形 DP 转移矩阵）并用 Kronecker 替换或 python-flint 完成独立重数符号推广'
              '（两轮内）；② 补平行非终端边 $h,g$ 的拓扑；',
              '当前队首（2026-11-06，R2331-A 后）：① 用树形 DP 转移矩阵证 (xiv) 的 '
              '$\\mathcal C(\\mathcal E+\\mathcal D)$ 被正部吸收，再用 Kronecker 替换完成'
              '独立重数推广（两轮内）；② 补平行非终端边 $h,g$ 的拓扑；', '10.5 queue')
    txt = rep(txt,
              '参考文档对齐（qwen3.8max 调研成果',
              REVIEW + '参考文档对齐（qwen3.8max 调研成果', '11.6 sixth review')
    dl = txt.count('\n')-before_lines
    db = len(txt.encode('utf-8'))-before_bytes
    old_diff = '(Δ行 +28, ΔB +26949)'
    tmp = '(Δ行 +%d, ΔB +%d)' % (28+dl, 26949+db)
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
