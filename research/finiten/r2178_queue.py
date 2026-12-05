# -*- coding: utf-8 -*-
"""Wrap-up (queue step of AGENT 0.2 step 3): rewrite the 队首 paragraph of 10.5."""
import io, os, shutil

P = 'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BK = 'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-03_pre_R2178queue.md'
OLDHEAD = '队首（2026-11-02 第十五次改写）'

NEW = r'''队首（2026-11-03 第十六次改写）：靶 $=$ $(L)$ 的无圈占比定律 $\sum_{k<k_{\max}}\Lambda_{\rm ref}(f(\kappa);c\kappa)=H(\kappa_q)n-o(n)$，其中 $f(\kappa)$ 为典型 $\mathcal A_{\kappa n}$ 中落在树分量的顶点占比，$\Lambda_{\rm ref}$ 由 $\pi_{\rm ref}(f;\mu)=\sum_jw_j(\mu)c_j(f)$（$c_j(f)=jf^{j-1}(1-f)+f^j$）定义（R2176-A）。两端参照：饱和端 $f=0$ 给 $\Lambda=\mu-\log(1+\mu)$、$\sum\Lambda=0.654n$（过冲，R2175-A 已判不可能），全树端 $f=1$ 给 $0$（欠冲）；目标均值 $0.457$（$c=3$）对应 $f^\ast=0.507$。可用工具：2-支配必要条件（R2177-A：每个外部点 $\ge2$ 个 $A$-邻）与最小去环集的度剩余界 $e(S)\le\frac12\sum_{s\in S}(\deg s-2)$。禁止项：全面乘积化（D-365）、单层一阶矩、层和并集界（R2173-A(ii) 的确定性 no-go）、$xy\in E_1$ 时的 R2131-A 简化（须用 R2174-A 的 $Y$ 项）。队列：① $f(\kappa)$ 的亏量与熵平衡律（$\tau(A)$ 与树分量尺寸分布的联合定律）；② 2-支配加 $t_S\le d-2$ 的顶层计数（条件独立起点）；③ 弱接触 $k_{\max}=\kappa_qn+o(n/\log n)$ 的可证形态；④ 用 R2174-A 转移公式做 $2$-连通核的 $T_{\rm c}\succeq0$ 归纳；⑤ M2 的 $(B)$ 侧（$d\ge6$）。'''


def main():
    assert os.path.exists(P)
    os.makedirs(os.path.dirname(BK), exist_ok=True)
    shutil.copy2(P, BK)
    s = io.open(P, encoding='utf-8', newline='').read()
    n0, b0 = s.count('\n'), len(s)
    assert s.count(OLDHEAD) == 1
    i = s.find(OLDHEAD)
    j = s.find('\n', i)
    assert j > i
    out = s[:i] + NEW + s[j:]
    assert out.count('|') == s.count('|')
    assert out.count('$') % 2 == 0
    assert out.count('\r') == 0 and out.count('\t') == 0
    io.open(P, 'w', encoding='utf-8', newline='').write(out)
    o2 = io.open(P, encoding='utf-8', newline='').read()
    assert o2 == out
    print('queue ok: lines %d -> %d (d=%+d), bytes %d -> %d (d=%+d)'
          % (n0, o2.count('\n'), o2.count('\n') - n0, b0, len(o2), len(o2) - b0))
    print('pipes=%d dollar_even=%s lines=%d' % (o2.count('|'), o2.count('$') % 2 == 0, o2.count('\n')))


if __name__ == '__main__':
    main()
