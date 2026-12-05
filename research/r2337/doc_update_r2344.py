# -*- coding: utf-8 -*-
"""R2344-A documentation update: bipartition monotonicity counterexample,
K4 layer decomposition, full-support monomial factor."""
import io
import os
import shutil
import time

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
DOC = os.path.join(ROOT, '随机图去环数.md')

NEW0 = [
    r"最新 R = R2344-A（0/1 层四条局部门关闭：$K_4$ 八 splits 分解为“两极端负、六拆分正、和 $+33$”，二分单调性反例最负 $-4\,616\,376$（$16/32$ 为负，`mono_test.json`），全支撑系数在 $P_1..P_3$ 与 $K_{1,3}$ 上恒为 $2m_0m_2t^2$ 乘以正系数多项式；交叉引理仍 `GAP`，$\mathcal K$ 仍 `CONDITIONAL`。）",
    "",
    r"结论：R2344-A 说明交叉引理的正性只能来自同一 $F+H$ 层内多 splits 的整体抵消；逐对、泛环境、差分向量、二分单调四条局部门均关闭，P1a 未达成。",
    "",
    r"下一步：① 只在同一 $F+H$ 层做 splits 分解（$K_4$ 为最小样本）；② $2m_0m_2t^2$ 因子之外的余式正性；③ $(U)$ 侧不变（$A-H_q$ 恒等式）。",
]

RBODY = [
    r"**R2344-A（0/1 层四条局部门关闭与 $K_4$ 八 splits 分解；NO-GO 加 COMPUTATIONALLY_VERIFIED）**：探针头：$\mathcal G=\mathcal K$（取自 §0.0），对象 = $[z^S]B_\Sigma$（$S$ 为森林边集）的 splits 分解，量词 = 每森林 $S$、每边 $e$、每独立整重数，定义域 = 纯星图，状态 `FALSE`（二分单调）/`COMPUTATIONALLY_VERIFIED`（$K_4$ 分解与单项因子）/`GAP`（交叉引理）。$\mathcal P_1$ = 同层 splits 抵消结构；$\mathcal P_2$ = 余式正性。",
    r"**(i) 二分单调性为假（`FALSE`）**：记 $C(S)=\sum_{F\sqcup H=S}B(v_F,v_H)=[z^S]B_\Sigma$（$S$ 为森林边集），对森林 $S$ 与使 $S+e$ 仍为森林的边 $e$，测 $C(S+e)-C(S)=\sum_{\text{splits}}[B(M_ev_F,v_H)+B(v_F,M_ev_H)]$。`mono_test.py`（随机种子 $20261202$）在 $n=3..5$ 上得到 $32$ 个有效森林对，$16$ 个差分为负；最负例为 $n=5$、$S=\{(0,3),(0,2),(3,4)\}$、$e=(1,2)$、$M=((1,2,1),(2,2,2),(1,2,2),(2,0,0),(2,1,1))$，$\min=-4\,616\,376$（落盘 `mono_test.json`，含前 $5$ 个反例）。故“逐边加边单调”不能证明 0/1 层。",
    r"**(ii) $K_4$ 八 splits 分解（`COMPUTATIONALLY_VERIFIED`，精确整重数）**：取 $K_4$、边 $e=(1,2)$、$M=((1,2,0),(0,1,2),(0,0,1),(2,0,0))$，层 $S=\{0,1,3\}$ 的 $2^3=8$ 个 splits 中，两“极端”项 $(F,H)=(\varnothing,S)$ 与 $(S,\varnothing)$ 的最小系数分别为 $-107$ 与 $-72$（其和即 R2343-A(i) 的 $-179$），其余六个拆分的最小系数为 $2,5,3,5,3,4$，聚合最小系数 $+33>0$。故 R2343-A 的对称化配对反例不是交叉引理的漏洞，而是同一层内被六个拆分补偿的极端项；交叉引理的正确对象是整层 $C(S)$，不是任何一对。",
    r"**(iii) 全支撑单项因子（`COMPUTATIONALLY_VERIFIED`）**：在共享重数 $m_0,m_1,m_2$ 下，$P_1,P_2,P_3,K_{1,3}$ 的全 1 层系数 $[z^{1_S}]B_\Sigma$ 均恰为 $2m_0m_2t^2$ 乘以一个全部系数为正的多项式（$P_1$：$8m_0^2m_2t^3+\dots+3$；$P_2$：$63m_0^3m_2t^4+\dots+11$；$P_3$ 与 $K_{1,3}$ 同形，$K_{1,3}$ 另含因子 $1+(m_0+m_1+m_2)t$）。这是“0-2 边”支撑的读数；单项因子本身不改符号，不能当证明，只把义务压到余式。",
    r"**(iv) 状态与边界**：交叉引理仍 `GAP`，与 $B_\Sigma\succeq0$、$\mathcal K$ 的等价性（R2342-A(i)）不变；结合 R2343-A，逐对、泛环境、差分向量、二分单调四条局部门全部关闭。$K_4$ 分解表明下一步只能在同层 splits 的线性组合里找证书；$2m_0m_2t^2$ 因子不提供符号信息。$\mathcal K$ 的 `CONDITIONAL` 状态不变。",
    "",
]


REVIEW = [
    r"R2344 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：0/1 层四条局部门关闭、$K_4$ 八 splits 精确分解与全支撑单项因子，属结构性负结果级增量；不含 P1a 定理，期刊档次不变。硬伤清单：① 二分单调性的反例来自 `mono_test.py` 的 $32$ 个有效随机森林对（$16$ 负），有 `mono_test.json` 落盘，但仍是抽样；② $K_4$ 分解只是单层单图，不能外推为一般抵消形态；③ 单项因子 $2m_0m_2t^2$ 不提供符号信息，正文已声明，但引用时仍易误读为“已化简”；④ 四条局部门关闭不等于交叉引理无路，只否定这四类载体；⑤ 随机森林的顶点数只到 $5$。升档路径：① 把 $C(S)$ 写成对 splits 的显式二次型并寻找正定分解；② 在 $K_4$ 层上做符号证书（精确有理系数）后再试 $K_5$；③ 两轮无进展则按丙路径整理。改进以通过本审查为准。",
]


def assemble(old, dl, db):
    lines = old.split('\n')
    starts = [i for i, l in enumerate(lines) if l.startswith('最新 R = R2343-A')]
    assert len(starts) == 1, starts
    i0 = starts[0]
    assert lines[i0 + 1] == ''
    assert lines[i0 + 2].startswith('结论：')
    assert lines[i0 + 3] == ''
    assert lines[i0 + 4].startswith('下一步：')
    lines = lines[:i0] + NEW0 + lines[i0 + 5:]
    tops = [i for i, l in enumerate(lines) if l == '## 6 严格下界机器']
    assert len(tops) == 1, tops
    j = tops[0]
    assert lines[j - 1] == ''
    lines = lines[:j] + RBODY + ["(Δ行 +%d, ΔB +%d)" % (dl, db)] + [''] + lines[j:]
    while lines and lines[-1] == '':
        lines.pop()
    lines = lines + [''] + REVIEW + ['']
    return '\n'.join(lines)


def main():
    old = io.open(DOC, encoding='utf-8', newline='').read()
    assert old.endswith('\n')
    n_old = old.count('\n')
    b_old = len(old.encode('utf-8'))
    dl = db = 0
    for _ in range(8):
        new = assemble(old, dl, db)
        ndl = new.count('\n') - n_old
        ndb = len(new.encode('utf-8')) - b_old
        if (ndl, ndb) == (dl, db):
            break
        dl, db = ndl, ndb
    else:
        raise SystemExit('delta fixed point failed')
    assert new.count('|') == 0, 'pipe character'
    assert new.count('\r') == 0 and new.count('\t') == 0
    for k, line in enumerate(new.split('\n'), 1):
        if line.count('$') % 2:
            raise SystemExit('odd dollar at line %d' % k)
    assert '最新 R = R2344-A' in new
    assert new.count('R2344-A') >= 2
    new.encode('utf-8').decode('utf-8')
    bdir = os.path.join(ROOT, 'logs', 'backups')
    os.makedirs(bdir, exist_ok=True)
    stamp = time.strftime('%Y%m%d_%H%M%S')
    bak = os.path.join(bdir, '随机图去环数_before_R2344_%s.md' % stamp)
    shutil.copy2(DOC, bak)
    tmp = DOC + '.tmp_r2344'
    with io.open(tmp, 'w', encoding='utf-8', newline='\n') as f:
        f.write(new)
    os.replace(tmp, DOC)
    print('backup', bak)
    print('lines %d -> %d (delta %+d)' % (n_old, n_old + dl, dl))
    print('bytes %d -> %d (delta %+d)' % (b_old, b_old + db, db))
    print('pipes', new.count('|'), 'cr', new.count('\r'),
          'tabs', new.count('\t'))


if __name__ == '__main__':
    main()
