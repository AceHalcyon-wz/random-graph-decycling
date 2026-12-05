# -*- coding: utf-8 -*-
"""R2337-A documentation update: append one R block (before ## 6), replace
the §0.0 state block in place, append the adversarial review at EOF.
Atomic binary-safe write, doc_guard-style checks, fixed-point (delta) line."""
import io
import os
import shutil
import time

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
DOC = os.path.join(ROOT, '随机图去环数.md')

NEW0 = [
    r"最新 R = R2337-A（纯星图系数的独立重数正性：$\vert U\vert\le3$ 的五种拓扑——单边、$P_3$、$P_4$、$K_{1,3}$、三角形 $K_3$——上 $[x^\alpha]T_{\rm c}$ 在全部独立星重数与 $t$ 中逐单项为正，最小系数 $1/1/1/2/2$、项数 $63/679/6301/5991/354$；独立引擎在随机整重数上 $26/26$ 精确对撞，口径为 $[x^\alpha]T_{\rm c}=\frac12\sum A$）。前序：R2336-A $(U)$ 平方积分恒等式；R2335-A $\psi=\sinh\beta-\beta$ 与窗口闭式。",
    "",
    r"结论：$\mathcal K$ 仍 `CONDITIONAL`，P1a 未达成。R2337-A 解除 R2331-A(xii) 的“共享重数”限制并首次覆盖环状 $U$；对 $\vert U\vert\ge4$、混合 $\alpha$ 与一般灌木块未作断言。$(U)$ 路线状态不变：窗口 ① 的平方积分义务与 ② 的斜率半边仍未证。",
    "",
    r"下一步（$(U)$ 侧，按序）：① $A-H_q$ 的显号平方积分恒等式（端点值 $A(\kappa_q)=0.264461$）；② 窗口 $[\kappa_q-0.006373,\kappa_q]$ 上的单向斜率界；③ GAP-2/GAP-4 技术前置。$(L)$ 侧并行：把独立重数正性推到 $\vert U\vert=4$ 与混合 $\alpha$，并补灌木块聚合的显式闭式。",
]

RBODY = [
    r"**R2337-A（纯星图系数的独立重数正性：$\vert U\vert\le3$ 的全部拓扑；PROVED-符号恒等式加独立引擎门）**：探针头：$\mathcal G=[x^\alpha]T_{\rm c}\succeq0$ 于纯星图（取自 §0.0 的 $\mathcal K$），对象 = 系数 $[x^\alpha]T_{\rm c}=\frac12\sum_{T_F\uplus T_G=S_1}A(F_U,G_U)$（R2331-A(ix)），量词 = 每拓扑、每单项、每独立重数向量、每 $t$-次数，定义域 = 三终端互异、终端边权 $t$、非终端边独立变量 $x_e$、$\alpha\equiv1$ 的纯星图，状态 `PROVED`（对重数与 $t$ 全称的符号正性）/`GAP`（一般 $U$ 与混合 $\alpha$）。",
    r"**(i) 结果（PROVED-符号计算）**：把 R2331-A 卷积机器的 `shared=True` 改为每星独立重数 $(m^v_0,m^v_1,m^v_2)$，对 $\vert U\vert\le3$ 的五种拓扑计算 $2[x^\alpha]T_{\rm c}$：单边（2 星）$63$ 项、$\min 2$；$P_3$（3 星）$679$ 项、$\min 2$；$P_4$ $6301$ 项、$\min 2$；$K_{1,3}$ $5991$ 项、$\min 4$；$K_3$ $354$ 项、$\min 4$。故 $[x^\alpha]T_{\rm c}$ 在全部独立重数与 $t$ 中逐单项 $\ge1$，无负项。R2331-A(xii) 此前只证共享重数；本条解除该限制，并首次覆盖环状 $U$。",
    r"**(ii) 口径（PROVED-常数）**：脚本 `coefficient` 求和 $\sum A$，R2331-A(ix) 的系数为 $\frac12\sum A$，故全部读数按 $\frac12\sum A$ 报告（相差精确因子 $2$）。聚合口径：每个 $U$-森林分量收缩为单星、重数为分量内逐终端求和（保权双射，R2333-A(v) 的森林限制展开），再由 `A_merge.aggregate` 沿不交并卷积；单星聚合取 R2330-A(i)。",
    r"**(iii) 独立门（COMPUTATIONALLY_VERIFIED）**：`research/r2337/verify_indep.py` 与 `verify_indep3b.py` 用 `pure_star_mtp` 的全 $2^m$ 森林枚举独立算 $[x^\alpha]T_{\rm c}$，在随机整重数（$P_3$ 与 $K_3$ 取 $0..3$，$P_4$ 与 $K_{1,3}$ 取 $0..1$）上比对 $2[x^\alpha]T_{\rm c}$：$8+8+5+5=26/26$ 零失配；符号项数/最小值与落盘 JSON 一致（`research/r2337/indep_mults.json`、`indep_mults2.json`）。",
    r"**(iv) 边界与未决（GAP）**：只覆盖 $\alpha\equiv1$ 与 $\vert U\vert\le3$；$\vert U\vert\ge4$、混合 $\alpha$（$2$ 的分量）、一般灌木块（R2334-A(ii) 已判 $\Delta_f\not\succeq0$）均未触及。$\mathcal K$ 仍 `CONDITIONAL`，P1a 未达成；不得把本条读作 MTP$_{\rm star}$ 或 $(L)$ 的证明。",
]

REVIEW = r"R2337 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：把 R2331-A(xii) 的共享重数纯星系数正性推广到独立重数，并在 $\vert U\vert\le3$ 的五种拓扑（含首个环状 $U$）上给出逐单项正性的符号证书与独立引擎门，属证明完成级增量；若推广到任意树/森林 $U$，则 MTP$_{\rm star}$ 闭合、$(L)$ 半边成立，可升 Q1，当前 P1a 未解、期刊档次不变（二区）。硬伤清单：① 只有 $\vert U\vert\le3$ 且 $\alpha\equiv1$；$\vert U\vert=4$（15 个重数变量）与混合 $\alpha$ 未跑，禁止外推；② 纯星图只是 $F=\varnothing$ 的压缩靶，一般删缩分支的公共基类因子族仍由 R2331-A(vi) 的 $A_\Xi$ 承担，本条不触及 $A_\Xi$；③ 因子 $2$ 的口径必须显式写出（$[x^\alpha]T_{\rm c}=\frac12\sum A$），否则读数翻倍；④ 符号计算依赖“收缩分量 = 逐终端重数求和”的保森林双射与 R2330-A(i) 的单星聚合约定，正文须把该双射与聚合公式补齐后方可作定理引用；⑤ 独立门只到有限重数，不替代符号证明，但符号展开本身对重数全称，故本条可作定理使用（条件为 ④ 的约定审计）。升档路径：① 跑 $\vert U\vert=4$ 的 $P_5$ 与 $K_{1,4}$；② 先跑 $\alpha$ 的 $1/2$ 两片混合切片；③ 与 R2331-A(vi) 的 $A_\Xi$ 闭式合并，判定 $\mathcal K$ 的瓶颈是否只剩灌木块。改进以通过本审查为准，不以数值吻合或与证书一致为准。"


def build_rblock(dl, db):
    return RBODY + ["(Δ行 +%d, ΔB +%d)" % (dl, db)]


def assemble(old, dl, db):
    lines = old.split('\n')
    # locate the §0.0 block
    starts = [i for i, l in enumerate(lines) if l.startswith('最新 R = R2336-A')]
    assert len(starts) == 1, starts
    i0 = starts[0]
    assert lines[i0 + 1] == ''
    assert lines[i0 + 2].startswith('结论：')
    assert lines[i0 + 3] == ''
    assert lines[i0 + 4].startswith('下一步（$(U)$ 侧，按序）')
    lines = lines[:i0] + NEW0 + lines[i0 + 5:]
    # insert R block before ## 6
    tops = [i for i, l in enumerate(lines) if l == '## 6 严格下界机器']
    assert len(tops) == 1, tops
    j = tops[0]
    assert lines[j - 1] == ''
    lines = lines[:j] + build_rblock(dl, db) + [''] + lines[j:]
    text = '\n'.join(lines)
    # append review at EOF (old ends with a single newline)
    assert text.endswith('\n')
    text = text + '\n' + REVIEW + '\n'
    return text


def main():
    old = io.open(DOC, encoding='utf-8', newline='').read()
    assert old.endswith('\n')
    n_old = old.count('\n')
    b_old = len(old.encode('utf-8'))
    dl = db = 0
    for _ in range(6):
        new = assemble(old, dl, db)
        ndl = new.count('\n') - n_old
        ndb = len(new.encode('utf-8')) - b_old
        if (ndl, ndb) == (dl, db):
            break
        dl, db = ndl, ndb
    else:
        raise SystemExit('delta fixed point failed')
    # checks
    assert new.count('|') == 0, 'pipe character'
    assert new.count('\r') == 0, 'CR'
    assert new.count('\t') == 0, 'TAB'
    for k, line in enumerate(new.split('\n'), 1):
        if line.count('$') % 2:
            raise SystemExit('odd dollar at line %d' % k)
    assert new.count('R2337-A') >= 2
    assert '最新 R = R2337-A' in new
    new.encode('utf-8').decode('utf-8')
    # backup and atomic write
    bdir = os.path.join(ROOT, 'logs', 'backups')
    os.makedirs(bdir, exist_ok=True)
    stamp = time.strftime('%Y%m%d_%H%M%S')
    bak = os.path.join(bdir, '随机图去环数_before_R2337_%s.md' % stamp)
    shutil.copy2(DOC, bak)
    tmp = DOC + '.tmp_r2337'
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
