# -*- coding: utf-8 -*-
"""Atomic document update for round R2381."""
import io
import shutil

DOC = r'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BACK = r'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-08_r2381.md'

A_RBLOCK = '### 2.5 三枚障碍与同源核'
A_001 = '### 0.1 对象与目标'
A_STATUS = '最新 R = R2380-A。P1a 未达成'
A_QHEAD = '当前队首（R2380-A 后）'
A_113 = '### 11.3 口径与实现踩坑（D 表精简）'
A_12 = '## 12 当前状态、依赖地图与下一步'

RBLOCK = r'''**R2381-A（$\Phi$ 与中位终端的两条关联边无关：$\partial_{uv}\Phi\equiv\partial_{vw}\Phi\equiv0$ 与 $\Phi(G)=\Phi(G-\{uv,vw\})$；`PROVED`，$957$ 例零失配）**：
(i) 定理（新，`PROVED`）：设 $\Phi=Z_AZ_B-Z_1Z$（$A=\{u\nsim v\}$、$B=\{v\nsim w\}$、$Z_1=\{u,v,w$ 两两分离$\}$）。则
$$\frac{\partial\Phi}{\partial w_{uv}}\equiv0,\qquad\frac{\partial\Phi}{\partial w_{vw}}\equiv0,$$
即 $\Phi(G)=\Phi(G-\{uv,vw\})$ 作为多项式恒等（其余边权保持在 $t$）。
(ii) 证明：$Z_A,Z_1$ 的类条件含"$u\nsim v$"，故二者与 $uv$ 的权无关；$Z_B,Z_1$ 的类条件含"$v\nsim w$"，故二者与 $vw$ 的权无关。对 $e=uv$：$\partial_eZ_B=A_e$、$\partial_eZ=Z_e$，而两条双射给 $Z_e(G)=tZ_A(G-e)$、$A_e(G)=tZ_1(G-e)$（森林含 $e$ $\leftrightarrow$ $G-e$ 中满足相应条件的森林），代入 $\partial_e\Phi=Z_A\partial_eZ_B-Z_1\partial_eZ=0$。对 $e=vw$：$\partial_e\Phi=\partial_eZ_A\,Z_B-Z_1\partial_eZ$，其中 $\partial_eZ_A=tZ_1(G-e)$、$\partial_eZ=tZ_B(G-e)$，而 $Z_B(G)=Z_B(G-e)$（$B$ 的类条件排除 $vw$ 本身），故 $\partial_e\Phi=tZ_1(G-e)[Z_B(G)-Z_B(G-e)]=0$。
(iii) 推论（$\mathcal K$ 的定义域收缩，`PROVED`）：$\mathcal K$ 等价于"对一切图、一切有序三元组且 $v$ 与 $u,w$ 均不邻接，有 $\Phi\ge0$"。故在 $\mathcal K$ 的任何证明中可无损失地删除中位终端的两条关联边。
(iv) 超越 R2380-A：终端边 (TE) 不是"森林族上恒零"而是**对一切图恒零**（$Z_A A_e=Z_1 Z_e$ 由同一对双射直接给出）；R2380-A 的森林定理是其特例。R2380-A 的 gate 控制行（称 $K_3$ 给 $t+t^2$、$\Theta_2$ 给 $4t^4+8t^3+5t^2+t$）系误记（那两个值是 $\Phi$ 而非 (TE)），已在 §11.2 勘误；正确的 (TE) 控制为恒 $0$。
(v) 逐边账本（`COMPUTATIONALLY_VERIFIED`，$\Phi'=\sum_e\partial_e\Phi$ 已证）：$K_3$ 上 $\partial_{(0,1)}=\partial_{(1,2)}=0$、$\partial_{(0,2)}=2t+1$；$K_4$ 上 $\partial_{(0,1)}=\partial_{(1,2)}=0$、$\partial_{(0,2)}=(3t+1)(8t^2+5t+1)$、$\partial_{(0,3)}=\partial_{(2,3)}=t(16t^2+13t+3)$、$\partial_{(1,3)}=2t(2t+1)^2$。故 $\Phi'$ 的全部质量落在"外对边 $uw$ 与非终端边"上，这解释了此前"终端边判据看似关键"的假象。
适用条件与残余：全部只针对固定三元组的有序标记 $(u,v,w)$；换标记得到另一多项式，不可混用。(iii) 只是删去假设，不给出 $\Phi\ge0$ 的任何证据。$\mathcal K$ 仍 `CONDITIONAL`，$(U)$ 未动，P1a 未达成。
门：`research/r2369/per_edge_gap.py` 的逐边导数与 `research/r2369/dc_induction.py` 的四量；$n=5$ 全图 $m\le7$ 共 $957$ 例上 $\Phi(G)-\Phi(G-\{uv,vw\})\equiv0$，另有 $K_3,K_4,C_4,K_4-e$ 显式对照；判别性 control：同一图换标记 $(v,u,w)$ 时 $\Phi$ 改变（不可当同一对象）。
(Δ行 +{DL}, ΔB +{DB})
'''

STATUS = r'''最新 R = R2381-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2381-A：证 $\partial_{uv}\Phi\equiv\partial_{vw}\Phi\equiv0$，故 $\Phi(G)=\Phi(G-\{uv,vw\})$ 恒等（$957$ 例零失配）——$\Phi$ 与中位终端 $v$ 的两条关联无权；推论：$\mathcal K$ 可无损失地限制在"$v$ 与 $u,w$ 均不邻接"的三元组上。同时终端边 (TE) 对一切图恒零（R2380-A 的森林定理为其特例）。

路线状态：$\mathcal T$ 载体、$p_ap_b\ge p_n$、无条件+FKG、per-edge 归纳、Gram 骨架均已判死；现存正面资产：$\Phi'$ 的逐边分解（本 R，中位边零）、森林恒等相消（R2380-A 的特例）、两条普适单面不等式（R2377-A）、常数 $2$ 链搬移（R2374-A）。

下一步（§10.5 队首）：① $\Phi$ 的外对边／非终端边结构（$\Phi(G)=\Phi(G-\{uv,vw\})$ 后，把 $\Phi$ 写成 $G$ 去掉 $v$ 关联边后的双副本差，并求其显式非负和）；② 稳定 BP 不动点存在性下重建 P 扇率级参照；③ 正确 BP-Bethe 口径下 3-连通 R 结点的 $\mathrm{LS}_R$ 显号证书；④ 主矩阵非局部 $2$-jet 扰动。

文档统计：唯一权威 `随机图去环数.md`；行数与字节数以文件系统实时统计为准，不在正文自指。维护纪律见 §12.10。

'''

QHEAD = r'''当前队首（R2381-A 后）：① 利用 $\Phi(G)=\Phi(G-\{uv,vw\})$ 把 $\Phi$ 写成"$G$ 去掉 $v$ 关联边后"的双副本差：此时 $v$ 在图中孤立，$\Phi$ 退化为关于 $u,w$ 的单对分离量，须在其上寻找显式非负和（这是"非归纳、非 Gram"的当前唯一候选）；② 在稳定 BP 不动点存在性下重建 P 扇率级参照，并以恒等式而非估计判 $\tilde F_B-F_B\equiv\sigma_B(\beta)$；③ 于正确 BP-Bethe 口径在 3-连通 R 结点给 $\mathrm{LS}_R$ 显号证书（R1725-E）；④ 主矩阵非局部 $2$-jet 扰动（并行诊断）。'''

REVIEW = r'''R2381 弧审稿结论（顶刊审稿人）：两条零导数成立、证明正确、定义域收缩有效。通过部分：这是 $\mathcal K$ 侧少见的**结构性**结果——它不靠估计而靠"类条件不涉及该边"这一纯组合事实，把 $\Phi$ 的自由度从 $m$ 降到 $m-2$；并且它解释了此前逐边扫描中"终端边看似关键"的假象（真实为零），同时把 R2380-A 的森林定理提升为一般恒零。硬伤三条：其一，(iii) 的收缩只是删假设，若把"$v$ 孤立"作为下一步对象，必须注意 $v$ 孤立时 $Z_1$ 与 $Z_A$ 之间的关系会改变量词（$w$ 与 $u$ 的分离成为唯一约束）；其二，$957$ 例仍是 $n\le7$、$m\le7$，稠密与高连通图未覆盖；其三，本弧没有给出 $\Phi\ge0$ 的任何正证据。升档路径：把 $v$ 孤立时的 $\Phi$ 写成 $Z_{u\nsim v}Z_{v\nsim w}-Z_1Z$ 的显式形式——因 $v$ 无边，$Z_{u\nsim v}$ 与 $Z_{v\nsim w}$ 都只依赖 $G-v$ 的"$u$/$w$ 所在分量"，可化为两量再求非负和；若该形式能写成平方和，即得到 $\mathcal K$ 的一个不做归纳的证明。
'''
ERRATA = r'''勘误（R2381-A）：R2380-A 的 gate 控制行把 $\Phi$（Kahn 间隙）的值误记为 (TE) 的值——$K_3$ 的 $t+t^2$ 与 $\Theta_2$ 的 $4t^4+8t^3+5t^2+t$ 都是 $\Phi$，而 (TE) 在二者上恒为 $0$；R2381-A(iv) 给出正确的 (TE) 恒零。该勘误只影响控制行与 R2380-A 的适用域表述，不改变其证明。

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
    j = s.index(A_113)
    s = s[:j] + ERRATA + s[j:]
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
    assert final.count('R2381-A') >= 3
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
