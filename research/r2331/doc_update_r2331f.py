# -*- coding: utf-8 -*-
"""R2331 sixth increment: (xiii) P_k up to k=6, closed form for term counts,
constant-term recurrence, low-order recurrence no-go; 0.0/10.5 wording;
review note; diff; doc_guard.
"""
import io
import os
import shutil

ROOT = r'D:\Users\15272\Desktop\AI4MATH'
DOC = os.path.join(ROOT, '随机图去环数.md')
BACKUP = os.path.join(ROOT, 'logs', 'backups', '随机图去环数_pre_r2331f.md')

XIII = r'''**R2331-A(xiii)（路径族 $P_k$ 的 $k\le6$ 符号全正与低阶递推 no-go；COMPUTATIONALLY_VERIFIED 加 no-go）**：把 (xii) 的共享重数路径族推进到 $k=6$（$7$ 个非终端点、$6$ 条 $U$ 边、$64$ 个互补划分）：$\sum A_k=4m_0m_2t^2Q_k$，$Q_k$ 依次为 $12/25/44/70/104/147$ 个单项、最小系数 $8/32/128/356/900/2180$、全部零负项；项数有闭式 $q_k=\binom{k+4}{3}+\binom{k+2}{2}-1$（$k=1..6$ 逐项命中），$Q_k$ 的常数项 $3/11/33/89/225/545$ 满足非齐次递推 $a_k=3a_{k-1}-2a_{k-2}+3\cdot2^{k-2}\ (k\ge3)$，对应生成函数分母 $(1-y)(1-2y)^2$。二阶与三阶常系数（$t$-多项式系数、$\deg\le3$）线性递推在 $(m_0,m_1,m_2)=(1,1,1),(1,0,1),(2,1,3)$ 上均无解（`fit_recurrence.py`/`fit_recurrence3.py`/JSON），故 $\sum A_k$ 的全正性必须由变系数或含 $t$ 代数函数的生成函数承担，不能由低阶常系数递推给出。门：`A_sum_general.py`/JSON 的 sympy 符号展开，$\alpha_e\equiv2$ 的闭式与 (ix) 的 $36/36$ 归约对撞不变。
'''

REVIEW = ('R2331 五次审查（路径族结构，顶刊审稿人对抗审查，增量）。'
          '档次：把 $\\sum A$ 的全正性验证推到 $k=6$ 的符号级并给出项数闭式与常数项递推，'
          '同时排除低阶常系数递推，属瓶颈刻画级增量；P1a 未解，期刊档次不变（二区）。'
          '硬伤清单：① $k\\le6$ 仍是有限门，不得写成定理；'
          '② 共享重数（各点 $m_i$ 相同）是强假设，独立重数的符号展开在 $n_{nt}=4$ 超时未完成；'
          '③ 项数闭式 $q_k=\\binom{k+4}{3}+\\binom{k+2}{2}-1$ 由 $6$ 点拟合，未证；'
          '④ 常数项递推的指数项 $3\\cdot2^{k-2}$ 只验证到 $k=6$；'
          '⑤ 低阶递推无解不排除高阶或变系数递推，不得写成「无递推」。'
          '升档路径：① 构造含 $t$ 的生成函数分母（树形 DP 转移矩阵）并证其系数全正；'
          '② 用 Kronecker 替换或 python-flint 完成独立重数的符号推广；'
          '③ 二者失败则回 $\\partial\'$ 与紧化边界。'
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
    xii_idx = next(i for i, l in enumerate(lines)
                   if l.startswith('**R2331-A(xii)'))
    diff_idx = next(i for i in range(xii_idx, len(lines))
                    if lines[i].startswith('(Δ行 +'))
    assert lines[diff_idx-1].startswith('**R2331-A(xii)'), 'anchor'
    lines[diff_idx:diff_idx] = XIII.rstrip('\n').split('\n')
    txt = '\n'.join(lines)
    print('R(xiii) inserted', flush=True)

    txt = rep(txt,
              '$\\tfrac12\\sum A\\succeq_{\\rm coeff}0$（$545$ 例门、$36/36$ 归约对撞、'
              '$P_k$ 符号级 $k\\le4$ 全正、加同一因子的单调变换律已证，'
              '剩余为跨划分整体相消）；P1a 未达成，$(U)$ 未动。',
              '$\\tfrac12\\sum A\\succeq_{\\rm coeff}0$（$545$ 例门、$36/36$ 归约对撞、'
              '$P_k$ 符号级 $k\\le6$ 全正、变换律已证、低阶递推已排除，'
              '剩余为变系数生成函数的整体相消）；P1a 未达成，$(U)$ 未动。',
              '0.0 conclusion')
    txt = rep(txt,
              '下一步（唯一）：① 用指数公式把 $\\sum_{T_F}A$ 写成两个全正生成函数的 '
              'Hadamard 积并证系数全正（两轮内）；② 补平行非终端边拓扑；',
              '下一步（唯一）：① 构造含 $t$ 的变系数生成函数分母（树形 DP 转移矩阵）'
              '并用 Kronecker 替换或 python-flint 完成独立重数符号推广（两轮内）；'
              '② 补平行非终端边拓扑；', '0.0 next')
    txt = rep(txt,
              '当前队首（2026-11-06，R2331-A 后）：① 用指数公式/生成函数证 '
              '$\\sum_{T_F}A\\succeq_{\\rm coeff}0$ 的跨划分整体相消并推广到独立重数与任意树 $U$'
              '（两轮内）；② 补平行非终端边 $h,g$ 的拓扑；',
              '当前队首（2026-11-06，R2331-A 后）：① 构造含 $t$ 的变系数生成函数分母'
              '（树形 DP 转移矩阵）并用 Kronecker 替换或 python-flint 完成独立重数符号推广'
              '（两轮内）；② 补平行非终端边 $h,g$ 的拓扑；', '10.5 queue')
    txt = rep(txt,
              '参考文档对齐（qwen3.8max 调研成果',
              REVIEW + '参考文档对齐（qwen3.8max 调研成果', '11.6 fifth review')
    dl = txt.count('\n')-before_lines
    db = len(txt.encode('utf-8'))-before_bytes
    old_diff = '(Δ行 +26, ΔB +24789)'
    tmp = '(Δ行 +%d, ΔB +%d)' % (26+dl, 24789+db)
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
