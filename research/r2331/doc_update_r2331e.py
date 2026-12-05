# -*- coding: utf-8 -*-
"""R2331 fifth increment: (xi) transformation law, (xii) path-family closed
structure and merge no-go; 0.0/10.5 wording; review note; diff; doc_guard.
"""
import io
import os
import shutil

ROOT = r'D:\Users\15272\Desktop\AI4MATH'
DOC = os.path.join(ROOT, '随机图去环数.md')
BACKUP = os.path.join(ROOT, 'logs', 'backups', '随机图去环数_pre_r2331e.md')

XI = r'''**R2331-A(xi)（$A$ 系数在加同一因子下的单调变换律；PROVED-符号恒等式）**：设两因子族同时添加同一个基类因子 $f$（孤立非终端星或终端束），新聚合量按 $g_i'=g_fg_i$、$\alpha_i'=g_f\alpha_i+\alpha_fg_i$、$\beta_i',\gamma_i',\varepsilon_i'$ 同型、$D_i'=g_fD_i+\alpha_i(\beta_f+\gamma_f)+\beta_i(\alpha_f+\gamma_f)+\gamma_i(\alpha_f+\beta_f)$ 变换。由 (vi) 的 $A$ 闭式与 R2331-A(ii) 的 $W_f=\alpha_f\beta_f+\alpha_f\gamma_f+\beta_f\gamma_f=\varepsilon_f(g_f-1)$ 得$$A_{\rm new}=g_f^2A_{\rm old}+2g_1g_2\big[(g_f\gamma_f-\varepsilon_f)+\gamma_f^2\big]+2g_f\gamma_f(g_1\gamma_2+g_2\gamma_1),$$而 $g_f\gamma_f-\varepsilon_f\succeq_{\rm coeff}0$（星为 $m_0m_2t^2(1+(m_0+m_2)t)$、束为 $0$ 或 $mt$），其余量系数非负，故 $A_{\rm old}\succeq_{\rm coeff}0\Rightarrow A_{\rm new}\succeq_{\rm coeff}0$。推论：(ix) 的靶心 $\tfrac12\sum_{T_F}A$ 在「添加任意多孤立非终端星」下保持正性，剩余缺口精确化为 $\alpha_e=1$ 的非终端边（两族不同块合并）。门：`A_transform.py`/`A_transform_verify.py`/JSON 的 sympy 符号展开与 $200/200$ 精确恒等式（余项 $200/200$ 系数非负）。
'''

XII = r'''**R2331-A(xii)（路径族的符号闭式结构与合并不等式为假；COMPUTATIONALLY_VERIFIED 加 PROVED-no-go）**：对 $U=P_k$（$k=1..4$ 条边、$k+1$ 个非终端点）、各点重数同为 $(m_0,m_1,m_2)$、$\alpha_e\equiv1$，(ix) 的和有形状 $\sum A_k=4m_0m_2t^2Q_k$，sympy 给 $Q_k$ 为 $12/25/44/70$ 个单项、最小系数 $8/32/128/356$、零负项；每个 $t$-系数都是 $(m_0+m_1+m_2)^j$ 乘全正二次式（$k=4$ 的 $t^6$ 系数 $=2050\,m_0m_2(m_0+m_1+m_2)^4$），常数项 $3/11/33/89$。$\alpha_e\equiv2$ 给闭式 $\sum A=4t^2M_0M_2(1+M_0t)(1+M_2t)$、$M_i=\sum_vm_i^v$，与 R2330-A(iv)(b) 同型。反例侧：把 $\alpha_e=1$ 的两族互补划分逐项比较时 $A(F\cup e,G)+A(F,G\cup e)\not\succeq2A(F,G)$ —— 无约束 $12$ 变量与共享顶点集约束下各 $200$ 例检验均出现负 $t$-系数（`A_merge.py`/`A_merge_numeric.py`/JSON），故 $\sum A\succeq0$ 只能来自跨划分的整体相消，不能由逐项单调律得到；这是 (O2)「无单调载体」在压缩后靶心上的精确形式。门：`A_sum_general.py`/JSON、$36/36$ 归约对撞、$200/200$ 变换律。
'''

REVIEW = ('R2331 四次审查（变换律与整体相消瓶颈，顶刊审稿人对抗审查，增量）。'
          '档次：给出 $A$ 的精确单调变换律并把 $\\mathrm{MTP}_{\\rm star}$ 的最后缺口定位为'
          '「跨划分整体相消」，属机制级增量；P1a 未解，期刊档次不变（二区）。'
          '硬伤清单：① (xi) 只对「两族同时加同一因子」成立，不能用于 $\\alpha_e=1$ 的块合并；'
          '② (xii) 的 $Q_k$ 只在共享重数与 $P_k$（$k\\le4$）验证，独立重数的符号展开因规模超时未完成；'
          '③ 合并不等式的负值是值级读数，须排除「$2A(F,G)$ 不是正确归纳系数」的可能；'
          '④ $Q_k$ 的 $t$-系数因式分解只展示到 $k=4$，未给一般 $k$ 的生成函数；'
          '⑤ (ix) 的 $\\tfrac12$ 与三进制编码修正已入 §11.2，引用前须核对。'
          '升档路径：① 用指数公式把 $\\sum_{T_F}A$ 写成两个全正生成函数的 Hadamard 积并证系数全正；'
          '② 把 $Q_k$ 推广到独立重数与任意树 $U$；③ 二者失败则回 $\\partial\'$ 与紧化边界。'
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
    x_idx = next(i for i, l in enumerate(lines)
                 if l.startswith('**R2331-A(x)'))
    diff_idx = next(i for i in range(x_idx, len(lines))
                    if lines[i].startswith('(Δ行 +'))
    assert lines[diff_idx-1].startswith('**R2331-A(x)'), 'anchor'
    lines[diff_idx:diff_idx] = (XI.rstrip('\n').split('\n')
                                + XII.rstrip('\n').split('\n'))
    txt = '\n'.join(lines)
    print('R(xi)(xii) inserted', flush=True)

    txt = rep(txt,
              '$\\tfrac12\\sum A\\succeq_{\\rm coeff}0$（$545$ 例门、$36/36$ 独立对撞、'
              '$3$ 顶点符号级全正，未证）；P1a 未达成，$(U)$ 未动。',
              '$\\tfrac12\\sum A\\succeq_{\\rm coeff}0$（$545$ 例门、$36/36$ 归约对撞、'
              '$P_k$ 符号级 $k\\le4$ 全正、加同一因子的单调变换律已证，'
              '剩余为跨划分整体相消）；P1a 未达成，$(U)$ 未动。', '0.0 conclusion')
    txt = rep(txt,
              '下一步（唯一）：① 按 (ix) 的 $A$ 闭式证 $\\sum A\\succeq_{\\rm coeff}0$ 的归纳递推，'
              '并推广到 $4$ 个非终端点；② 补平行非终端边拓扑（两轮内）；',
              '下一步（唯一）：① 用指数公式把 $\\sum_{T_F}A$ 写成两个全正生成函数的 '
              'Hadamard 积并证系数全正（两轮内）；② 补平行非终端边拓扑；', '0.0 next')
    txt = rep(txt,
              '当前队首（2026-11-06，R2331-A 后）：① 按 (ix) 的 $A$ 闭式证 '
              '$\\sum A\\succeq_{\\rm coeff}0$ 的归纳递推并推广到 $n_{nt}=4$（两轮内）；'
              '② 补平行非终端边 $h,g$ 的拓扑；',
              '当前队首（2026-11-06，R2331-A 后）：① 用指数公式/生成函数证 '
              '$\\sum_{T_F}A\\succeq_{\\rm coeff}0$ 的跨划分整体相消并推广到独立重数与任意树 $U$'
              '（两轮内）；② 补平行非终端边 $h,g$ 的拓扑；', '10.5 queue')
    txt = rep(txt,
              '参考文档对齐（qwen3.8max 调研成果',
              REVIEW + '参考文档对齐（qwen3.8max 调研成果', '11.6 fourth review')
    dl = txt.count('\n')-before_lines
    db = len(txt.encode('utf-8'))-before_bytes
    old_diff = '(Δ行 +23, ΔB +21229)'
    tmp = '(Δ行 +%d, ΔB +%d)' % (23+dl, 21229+db)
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
