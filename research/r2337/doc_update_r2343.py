# -*- coding: utf-8 -*-
"""R2343-A documentation update: three pointwise-route counterexamples."""
import io
import os
import shutil
import time

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
DOC = os.path.join(ROOT, '随机图去环数.md')

NEW0 = [
    r"最新 R = R2343-A（三条逐点路线否证：$K_4$ 上对称化配对反例 $\min-179$（$405/25465$ 对为负）、泛环境非对角反例 $\min-8$（$776$ 个负单项式）、差分向量反例（最正 $+2.0\times10^7$）；交叉引理仍只能按 $F+H$ 聚合分组，$B_\Sigma\succeq0$ 与 $\mathcal K$ 状态不变。）",
    "",
    r"结论：R2343-A 否定“逐对正性、泛环境逐项、差分向量”三条证明路线，不触及交叉引理本身；P1a 未达成，$\mathcal K$ 仍 `CONDITIONAL`。",
    "",
    r"下一步：① 只在 $F+H$ 聚合层寻找新分解（双指标 $V_{U/S,-T}$）；② 用 $K_4$ 反例定位聚合抵消的最小结构；③ $(U)$ 侧不变（$A-H_q$ 恒等式）。",
]

RBODY = [
    r"**R2343-A（三条逐点路线否证：$K_4$ 对称化配对、泛环境非对角、差分向量；NO-GO）**：探针头：$\mathcal G=\mathcal K$（取自 §0.0），对象 = 交叉引理的三类逐点强化，量词 = 每图、每边、每对森林、每整重数，定义域 = 纯星图，状态 `FALSE`（三条强化）/`GAP`（交叉引理本身）。$\mathcal P_1$ = 聚合层新分解；$\mathcal P_2$ = 反例最小结构定位。",
    r"**(i) 逐对对称化引理为假（`FALSE`，精确反例）**：在 $K_4$（$n=4$、全部 $6$ 条边）上取边 $e=(1,2)$、重数 $M=((1,2,0),(0,1,2),(0,0,1),(2,0,0))$、$F=\varnothing$、$H=\{0,1,3\}$，则 $B(v_F,w_H)+B(v_H,w_F)$ 的 $t$-多项式含系数 $-179$（`pair_sym_rand.py`；$60$ 图、$25465$ 对、$405$ 对为负）。故“逐对非负”不能作为交叉引理的中间引理：${\rm Cross}$ 的正性只能来自同一 $F+H$ 层内的聚合抵消。对角项仍非负：$u,v$ 同块时 $B(v_F,w_F)=Q(v_F)\succeq0$，异块时 $B(v_F,w_F)$ 是基合并不等式经 $R$ 共轭，仍非负。",
    r"**(ii) 泛环境非对角引理为假（`FALSE`）**：把 R2342-A(iii) 的 $M_{01}+M_{10}$ 中环境 $R$ 取为任意六分量聚合（不要求来自森林和），在 $A=(2,0,0)$、$B=(2,0,0)$、$M=0$、$g_R=e_R=1$、其余 $R$ 分量 $0$ 处出现 $-2t^4$：全式 $3800$ 项、$\min-8$、$776$ 个负单项式（`leaf_pointwise.py`）。故 R2342-A(iii) 的有限验证只对“由森林和产生的 $W$”成立，不能升级为任意聚合的逐项恒等式；叶边归纳因此仍未证。",
    r"**(iii) 差分向量不等式为假（`FALSE`）**：设 $u_1={\rm star}(B)\otimes X$、$u_2=X^{+B}$、$v_1={\rm star}(B)\otimes Y$、$v_2=Y^{+B}$，则 $M_{01}+M_{10}=M_{00}+M_{11}-B(u_1-u_2,v_1-v_2)$。若 $B(u_1-u_2,v_1-v_2)\le0$ 则非对角引理自动成立；该不等式在单边、$P_3$、$K_{1,3}$、$K_3$ 上均假（最正系数 $+20\,124\,264$，$K_{1,3}$ 一族 $188$ 个正单项式；`leaf_diff.py`）。故“差分向量负相关”的 Cauchy–Schwarz 型捷径关闭。",
    r"**(iv) 保留与边界**：R2341-A 的 $Q$-卷积恒等式、星因子共轭恒等式、删除—收缩分解与 R2342-A 的等价式全部不受影响；交叉引理仍为 `GAP`，其有限实例（$P_3$ 双边、$K_3$、$P_4/K_{1,3}$ 共享重数、$120$ 图随机门）与 $B_\Sigma\succeq0$ 的森林侧证据不变。$\mathcal K$ 的 `CONDITIONAL` 状态不变；本条只排除三条错误证明路线。",
    "",
]


REVIEW = [
    r"R2343 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：三条精确 no-go（逐对对称化、泛环境逐项、差分向量），属结构性负结果级增量；不含 P1a 定理，期刊档次不变。硬伤清单：① $K_4$ 反例只否定逐对非负，不否定交叉引理；② 反例使用整重数 $0..2$，是精确系数而非浮点；③ 泛环境反例的 $R$ 未必来自森林和，不能据此否定叶边归纳；④ 差分向量反例不排除其它非 Cauchy–Schwarz 分解；⑤ 随机门（$60$ 图/$25465$ 对）仍非全称。升档路径：① 在 $K_4$ 反例处检查同一 $F+H$ 层的聚合值，提炼抵消的最小结构；② 以双指标对象 $V_{U/S,-T}$ 重写 $M_{01}+M_{10}$ 的聚合层；③ 若两轮无实质推进，把三条 no-go 与已证族并入报告。改进以通过本审查为准。",
]


def assemble(old, dl, db):
    lines = old.split('\n')
    starts = [i for i, l in enumerate(lines) if l.startswith('最新 R = R2342-A')]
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
    assert '最新 R = R2343-A' in new
    assert new.count('R2343-A') >= 2
    new.encode('utf-8').decode('utf-8')
    bdir = os.path.join(ROOT, 'logs', 'backups')
    os.makedirs(bdir, exist_ok=True)
    stamp = time.strftime('%Y%m%d_%H%M%S')
    bak = os.path.join(bdir, '随机图去环数_before_R2343_%s.md' % stamp)
    shutil.copy2(DOC, bak)
    tmp = DOC + '.tmp_r2343'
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
