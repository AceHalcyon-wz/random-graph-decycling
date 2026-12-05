# -*- coding: utf-8 -*-
"""R2175 fix: correct clause (v) (cap model overshoots; profile is an interpolation)
and refresh delta numbers of R2175-A vs pre_R2175 backup."""
import io, os, shutil

P = 'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BK = 'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-03_pre_R2175.md'
BK2 = 'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-03_pre_R2175fix.md'

OLD = r'''(v) 饱和模型与条件引理（PROVED-一行加 OPEN 路线）：若 $A$ 的所有分量皆单圈（$\tau(A)=\vert A\vert-\vert E(A)\vert=0$，R2147-A(ii)），则外部点 $v$ 的可加条件退化为 $d_A(v)\le1$，其 Poisson 极限给 $\pi^{\rm cap}(\mu)=e^{-\mu}(1+\mu)$、$\Lambda^{\rm cap}(\mu)=\mu-\log(1+\mu)$（$\mu=c\kappa$；与 $\Lambda^{\rm cap}-\Lambda^{\rm ann}=1+\log\frac{\mu}{1+\mu}$ 逐点一致）；$c=3$ 的平均 $\Lambda^{\rm cap}\approx1.32>0.457$，故饱和化足以供 $(L)$。一般情形有精确一行：$\mathbf 1[v\ \text{可加}]\le\mathbf 1[d_A(v)\le1]+\mathbf 1[v\in B(A)]$（$B(A)$ 为与 $A$ 的树分量相邻的外部顶点集），故
$$\pi_k\ \le\ \overline{\mathbb P}_k(d\le1)+\frac{\mathbb E\vert B(A)\vert}{n-k},$$
其中横线为对 $A\in\mathcal A_k$ 的平均。于是 $(L)$ 的充分条件收缩为一句可判定的结构断言：典型 $\mathcal A_k$ 的树分量亏量 $\tau(A)$ 与树边界 $\vert B(A)\vert$ 均为 $o(n)$，且平均 $d_A(v)$ 的 $t^1$-矩不超 Poisson 型。此路线仍 `OPEN`，但它是把 $(L)$ 从"计数塌缩"改写为"$\tau$ 与 $B$ 的 $o(n)$ 控制"的第一条显式入口。'''

NEW = r'''(v) 饱和模型的过冲与 profile 的真正插值（PROVED 加 no-go）：若 $A$ 的所有分量皆单圈（$\tau(A)=\vert A\vert-\vert E(A)\vert=0$，R2147-A(ii)），则外部点 $v$ 的可加条件退化为 $d_A(v)\le1$，Poisson 极限给 $\pi^{\rm cap}(\mu)=e^{-\mu}(1+\mu)$、$\Lambda^{\rm cap}(\mu)=\mu-\log(1+\mu)$（$\mu=c\kappa$；与 $\Lambda^{\rm cap}-\Lambda^{\rm ann}=1+\log\frac{\mu}{1+\mu}$ 逐点一致）。但"逐层 $\pi_k\le\pi^{\rm cap}_k$"不可能成立：$c=3$ 时 $\sum_{k<k_{\max}}\Lambda^{\rm cap}_k=\kappa_qn\cdot0.7560=0.654n$（$\mu_q=c\kappa_q=2.5956$ 上的显式积分平均），超过恒等式允许的上界 $\log\binom{n}{k_{\max}}=H(\kappa_q)n=0.3956n$（否则 $N_{k_{\max}}<1$）。故真实 profile 严格夹在两端：$\sum\Lambda^{\rm ann}=0.131n<\sum\Lambda=0.396n<\sum\Lambda^{\rm cap}=0.654n$——$(L)$ 是退火与饱和之间的真正插值，插值参数就是树分量结构。精确一行：$\mathbf 1[v\ \text{可加}]\le\mathbf 1[d_A(v)\le1]+\mathbf 1[v\in B(A)]$（$B(A)$ 为与 $A$ 的树分量相邻的外部顶点集），故
$$\pi_k\ \le\ \overline{\mathbb P}_k(d\le1)+\frac{\mathbb E\vert B(A)\vert}{n-k},$$
其中横线为对 $A\in\mathcal A_k$ 的平均。该式给出正确的上界方向（即 $\Lambda$ 的下界），但它在饱和极限下过冲，故不能单独闭合 $(L)$：必须同时给出 $B(A)$ 项的正贡献（树分量令可加概率回升），即需要 $\tau$ 分布与 $\vert B\vert$ 均值的双侧配对，而非单侧 $o(n)$。路线仍 `OPEN`。'''

OLDNUM = '（Δ行 $+21$，ΔB $+2445$）'
OLD00 = r'① 树分量亏量 $\tau(A)$ 与树边界 $\vert B(A)\vert$ 的 $o(n)$ 判定（把 $\pi_k\le\pi^{\rm cap}_k+o(1)$ 变成 $(L)$）'
NEW00 = r'① $\tau(A)$ 分布与 $\vert B(A)\vert$ 均值的定量配对（profile 的插值参数；饱和端已判过冲）'


def main():
    assert os.path.exists(P) and os.path.exists(BK)
    shutil.copy2(P, BK2)
    s = io.open(P, encoding='utf-8', newline='').read()
    b = io.open(BK, encoding='utf-8', newline='').read()
    assert s.count(OLD) == 1, s.count(OLD)
    assert s.count(OLDNUM) == 1, s.count(OLDNUM)
    assert s.count(OLD00) == 1, s.count(OLD00)
    base = (s.replace(OLD, NEW, 1)
             .replace(OLDNUM, '（Δ行 $@@DL@@$，ΔB $@@DB@@$）', 1)
             .replace(OLD00, NEW00, 1))

    def assemble(dl, db):
        return base.replace('@@DL@@', dl).replace('@@DB@@', db)

    dl, db = '0', '0'
    for _ in range(80):
        out = assemble(dl, db)
        d1, d2 = out.count('\n') - b.count('\n'), len(out) - len(b)
        if str(d1) == dl and str(d2) == db:
            break
        dl, db = str(d1), str(d2)
    out = assemble(dl, db)
    assert out.count('\n') - b.count('\n') == int(dl)
    assert len(out) - len(b) == int(db)
    assert out.count('|') == s.count('|')
    assert out.count('$') % 2 == 0
    assert out.count('\r') == 0 and out.count('\t') == 0
    io.open(P, 'w', encoding='utf-8', newline='').write(out)
    o2 = io.open(P, encoding='utf-8', newline='').read()
    assert o2 == out
    print('fix ok: vs backup lines %+d bytes %+d; abs lines %d bytes %d'
          % (int(dl), int(db), o2.count('\n'), len(o2)))
    print('pipes=%d dollars_even=%s' % (o2.count('|'), o2.count('$') % 2 == 0))


if __name__ == '__main__':
    main()
