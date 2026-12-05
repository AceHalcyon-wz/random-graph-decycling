# -*- coding: utf-8 -*-
"""Atomic document update for round R2371."""
import io
import shutil

DOC = r'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BACK = r'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-08_r2371.md'

A_RBLOCK = '### 2.5 三枚障碍与同源核'
A_001 = '### 0.1 对象与目标'
A_STATUS = '最新 R = R2370-A。P1a 未达成'
A_QHEAD = '当前队首（R2370-A 后）'
A_12 = '## 12 当前状态、依赖地图与下一步'

RBLOCK = r'''**R2371-A（Kahn 间隙的逐边导数分解与单边单调性路线；恒等式与判据链 `PROVED`，逐边不等式 `GAP`，门 `COMPUTATIONALLY_VERIFIED`）**：
(i) 逐边导数分解（新，`PROVED`）：令 $\Phi=Z_AZ_B-Z_1Z$（边权一律记 $t$），$\partial_e$ 为对边 $e$ 权重的偏导。Euler 齐次性给出精确恒等式
$$\Phi'(t)=\sum_{e}\partial_e\Phi(t),\qquad \Phi(0)=0.$$
(ii) 判据链（`PROVED`）：$\Phi\succeq_{\rm coeff}0\Rightarrow$ 逐边系数非负 $\Rightarrow\forall e:\partial_e\Phi\ge0\Rightarrow\Phi'\ge0\Rightarrow\Phi\ge0\iff\mathcal K$。第三条即逐边值判据，它把双向两副本的全局不等式降为**单边标记**不等式，靶形与 R2331-A 的单边基例机器同类，且完全绕开 R2370-A 的环化残余 $R$（逐边标记只标记一条边）。
(iii) 逐边项结构（`PROVED`）：$e=uv$ 时 $\partial_eZ_A=\partial_eZ_1=0$，$\partial_e\Phi=Z_A\partial_eZ_B-Z_1\partial_eZ$；$e=vw$ 时 $\partial_e\Phi=\partial_eZ_A\,Z_B-Z_1\partial_eZ$；$e=uw$ 时 $\partial_e\Phi=\partial_eZ_AZ_B+Z_A\partial_eZ_B-Z_1\partial_eZ$；非终端边四端俱全。$e=uv$ 型经"含边森林 ↔ 收缩图森林"改写成 $Z_{u\nsim v}(G)\,Z_{z\nsim w}(G/uv)\ge Z_1(G)\,Z(G/uv)$（$z$ 为 $u,v$ 的像），即收缩后"$z$ 分离 $w$"的森林质量比不低于原图"三分全分离"的质量比。
(iv) 门（`COMPUTATIONALLY_VERIFIED`）：$142$ 图、$767$ 条边（$n\le7$、$m\le9$、终端固定 $0,1,2$）：$\Phi'=\sum_e\partial_e\Phi$ 零失配；逐边 $\partial_e\Phi\ge0$ 在 $t=k/6$（$k=1..24$）网格上零负例；$\Phi\ge0$ 零负例。判别性 control：$P_4$ 各项恒 $0$；$K_3$ 给 $\Phi=t+t^2$ 且三条边的 $\partial_e\Phi$ 全正。
(v) 残余（`GAP`）：逐边值判据的证明未建。终端—终端边收缩后仍是非线性两因子比较（$Z_{z\nsim w}(G/uv)$ 与 $Z(G/uv)$ 同图不同约束，不能约化为单点概率）；非终端边四端耦合。
适用条件与残余：$\Phi$ 只在均匀边权下定义，逐边导数取 $t>0$；(iv) 为网格判据、非符号证明，故不升 `PROVED`；(ii) 的判据链只在 $\Phi(0)=0$ 下成立（已核）。$\mathcal K$ 仍 `CONDITIONAL`，$(U)$ 未动，P1a 未达成。
门：`research/r2369/per_edge_gap.py` 与 `decycling_results/finiten/r2371_per_edge_gap.json`；逐边导数按"森林掩码含边 $e$、权 $t^{\vert F\vert-1}$"精确计数，三条统计量均为整系数多项式逐项比较。
(Δ行 +{DL}, ΔB +{DB})
'''

STATUS = r'''最新 R = R2371-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2371-A：$\Phi=Z_AZ_B-Z_1Z$ 满足精确恒等式 $\Phi'(t)=\sum_e\partial_e\Phi(t)$（$\Phi(0)=0$），故判据链 $\Phi\succeq_{\rm coeff}0\Rightarrow$ 逐边系数非负 $\Rightarrow\forall e:\partial_e\Phi\ge0\Rightarrow\Phi'\ge0\Rightarrow\mathcal K$；逐边不等式把两副本全局比较降为单边标记形，绕开 R2370-A 的环化残余。门：$142$ 图/$767$ 边逐边与总和非负、恒等式零失配。

路线状态：$\mathcal T$ 载体路线由 R2369-A(v) 关闭；偏置区充分条件 $p_ap_b\ge p_n$ 由 R2370-A(v) 否证；$T_c/Z^2=p_c-\mathrm{Cov}(\mathbf 1_{u\nsim v},\mathbf 1_{v\nsim w})$ 与逐边判据为当前两条精确读法。

下一步（§10.5 队首）：① 逐边不等式 $\partial_e\Phi\ge0$（先攻终端—终端边，其收缩形为 $Z_{u\nsim v}(G)Z_{z\nsim w}(G/uv)\ge Z_1(G)Z(G/uv)$）；② 稳定 BP 不动点存在性下重建 P 扇率级参照并判 $\tilde F_B-F_B\equiv\sigma_B(\beta)$；③ 正确 BP-Bethe 口径下 3-连通 R 结点的 $\mathrm{LS}_R$ 显号证书；④ 主矩阵非局部 $2$-jet 扰动；⑤ 替代载体（Gram/PSD 与 $\mathcal T$ 均已判死，需全新结构）。

文档统计：唯一权威 `随机图去环数.md`；行数与字节数以文件系统实时统计为准，不在正文自指。维护纪律见 §12.10。

'''

QHEAD = r'''当前队首（R2371-A 后）：① 逐边不等式 $\partial_e\Phi\ge0$（$t>0$，全部边）；第一里程碑为终端—终端边，收缩形 $Z_{u\nsim v}(G)\,Z_{z\nsim w}(G/uv)\ge Z_1(G)\,Z(G/uv)$；第二个里程碑为非终端边四端耦合形，可直接复用 R2331-A 的单边基例机器；② 在稳定 BP 不动点存在性下重建 P 扇率级参照，并以恒等式而非估计判 $\tilde F_B-F_B\equiv\sigma_B(\beta)$；③ 于正确 BP-Bethe 口径在 3-连通 R 结点给 $\mathrm{LS}_R$ 显号证书（R1725-E）；④ 主矩阵非局部 $2$-jet 扰动（并行诊断）；⑤ 队首④ 关闭后的替代载体（Gram/PSD 与 $\mathcal T$ 均已判死）。R2371-A 取代原 ① 的"环化残余注入"：逐边标记把该残余消去，故不再以 $R$ 为主靶。'''

REVIEW = r'''R2371 弧审稿结论（顶刊审稿人）：判据链成立，逐边不等式未证。通过部分：$\Phi'(t)=\sum_e\partial_e\Phi(t)$ 是精确恒等式（Euler 齐次性，$m$ 条独立边权在均匀点求值），配合 $\Phi(0)=0$ 给出"逐边值判据 $\Rightarrow\mathcal K$"；逐边判据的靶形是单边标记不等式，与 R2331-A 的单边基例机器同型，且绕开 R2370-A 的 $R$ 残余。$142$ 图/$767$ 边零负例、恒等式零失配、$P_4$ 与 $K_3$ 判别性对照成立。硬伤三条：其一，逐边判据严于 $\Phi'\ge0$，故本弧没有降低难度、只是换了坐标；其实际价值取决于终端边收缩形能否被现有单边机器证到，这一点本弧未验证；其二，门为 $t=k/6$ 网格值判据，非符号判据，遇到近零余量实例可能漏检，须补系数级或区间算术；其三，"$P_4$ 各项恒 $0$"同时说明该判据在树族上是等式而非严格分离，任何依赖正余量的证明策略都要先处理树族退化。升档路径：先证 $e=uv$ 的收缩两因子不等式（$Z_{z\nsim w}(G/uv)/Z(G/uv)\ge Z_1(G)/Z_A(G)$），它只涉及单图的两个类概率比；再证 $e=uw$ 的三项形；最后处理非终端边。改进以终端边收缩形通过审查为准，不以门全绿为准。
'''

def build(s, dl, db):
    rblock = RBLOCK.replace('{DL}', str(dl)).replace('{DB}', str(db))
    i = s.index(A_RBLOCK)
    s = s[:i] + rblock + '\n' + s[i:]
    j = s.index(A_STATUS)
    k = s.index(A_001, j)
    s = s[:j] + STATUS + s[k:]
    j = s.index(A_QHEAD)
    k = s.index('\n', j)
    s = s[:j] + QHEAD + s[k:]
    j = s.index(A_12)
    s = s[:j] + REVIEW + '\n' + s[j:]
    return s


def main():
    raw = io.open(DOC, encoding='utf-8', newline='').read()
    old_lines = raw.count('\n')
    old_bytes = len(raw.encode('utf-8'))
    shutil.copy2(DOC, BACK)
    dl, db = 0, 0
    for _ in range(10):
        cand = build(raw, dl, db)
        ndl = cand.count('\n') - old_lines
        ndb = len(cand.encode('utf-8')) - old_bytes
        if (ndl, ndb) == (dl, db):
            break
        dl, db = ndl, ndb
    final = build(raw, dl, db)
    assert final.count('### 2.5 三枚障碍与同源核') == 1
    assert final.count('R2371-A') >= 4
    assert final.count('|') == raw.count('|')
    assert '\r' not in final and '\t' not in final
    for ln in (STATUS + QHEAD + REVIEW).split('\n'):
        assert ln.count('$') % 2 == 0, ln[:50]
    with io.open(DOC, 'w', encoding='utf-8', newline='\n') as fh:
        fh.write(final)
    print('OK lines', final.count('\n'), 'bytes', len(final.encode('utf-8')),
          'delta', final.count('\n') - old_lines, len(final.encode('utf-8')) - old_bytes)


if __name__ == '__main__':
    main()
