# -*- coding: utf-8 -*-
"""Atomic single-writer update for R2185-A: one R block, 0.0 (3 lines),
10.5 queue head, 11.6 review increment, 12.10 statistics.
"""
import io
import json
import os
import re
import shutil

ROOT = 'd:/Users/15272/Desktop/AI4MATH'
P = os.path.join(ROOT, '随机图去环数.md')
FP = os.path.join(ROOT, 'logs', 'doc_fingerprint.json')
BK = os.path.join(ROOT, 'logs', 'backups', 'decycling_2026-11-04_pre_R2185.md')

RBLOCK = r'''
**R2185-A（$(U)$ 与 $(L)$ 同源的深层形态：单一 $\mathrm{Var}(f)=O(1/n)$ 同时抑制两侧高阶项；PROVED 加 CONDITIONAL 加 COMPUTATIONALLY_VERIFIED）**

(i) 锐 Lipschitz 常数（PROVED，sympy）：对 $\pi_{\rm ref}(f;\mu)=e^{-x}(1+x)$、$x=\mu(1-f)$，$\partial_f\pi_{\rm ref}=\mu xe^{-x}$、$\partial_f^2\pi_{\rm ref}=\mu^2(x-1)e^{-x}$；故 $\sup_{x\ge0}\vert\partial_f\pi_{\rm ref}\vert=\mu/e$（在 $x=1$）、$\sup\vert\partial_f^2\pi_{\rm ref}\vert=\mu^2$（在 $x=0$），从而对 $\mu_k$ 下任意随机 $f$
$$\big\vert\mathbb E_{\mu_k}[\pi_{\rm ref}(f)]-\pi_{\rm ref}(\bar f_k)\big\vert\le\tfrac{\mu^2}{2}\mathrm{Var}_{\mu_k}(f),\qquad \mathrm{Var}_{\mu_k}\big(\pi_{\rm ref}(f)\big)\le\tfrac{\mu^2}{e^2}\mathrm{Var}_{\mu_k}(f).$$

(ii) 共同浓度假设（CONDITIONAL 于 R2180-A 的 annealed fresh-$v$ 加 Poisson 极限加 $O(1)$ 树分量口径）：设 whp 对一切 $k<K$ 有 $\mathrm{Var}_{\mu_k}(f)\le C/n$。则 (a) $(U)$ 侧由 $\bar g_k\approx(n-k)\mathbb E[\pi_{\rm ref}(f)]$ 得 $\mathrm{Var}_{\mu_k}(g)=O(n)$，代入 R2184-A(iii) 的 (VC) 在 bulk（$\bar g_k=\Theta(n)$）成立，故 $R_{k+1}\ge R_k$、斜率半边归约顶层单点；(b) $(L)$ 侧 $\Lambda_k=-\log\mathbb E[\pi_{\rm ref}(f)]=\Lambda_{\rm ref}(\bar f_k)+O(\mu^2\mathrm{Var}(f)/\pi_k)=\Lambda_{\rm ref}(\bar f_k)+O(1/n)$，累计误差 $O(1)=o(n)$，故 R2179-A(ii) 的逐层积分方程由参考族模型等式升为**渐近定理**，R2180-A(iii) 的必要条件随之可饱和。结论：两侧不独立，但 R2182-A(ii) 已否"相加相消"；正确形态是**共享的二阶矩抑制**——一个 $\mathrm{Var}(f)=O(1/n)$ 同时压住 $(U)$ 的 bulk 与 $(L)$ 的参考模型误差。

(iii) 精确枚举门（COMPUTATIONALLY_VERIFIED）：$28$ 个图（$24$ 个 ER $n=8..11$、$c=3/4/6$ 加 $4$ 个 $K_{a,b}$），逐层精确算 $f(A)$ 为 $G[A]$ 中落在树分量的顶点占比。ER 上 $n\,\mathrm{Var}_{\mu_k}(f)\le2.513$（即 $\mathrm{Var}(f)=O(1/n)$）、$R_k$ 递增 $24/24$、(VC) 全层成立 $20/24$；$K_{a,b}$ 的违例层 $k=4$ 给 $\mathrm{Var}(f)\approx0.245=\Theta(1)$、$\bar f\approx0.57$–$0.62$ 两极分化、(VC) 失败且 $R_5<R_4$，与 (ii) 的机制逐位对应。sympy 对两条导数与锐常数零残差。

(iv) 状态与限制：R2181-A(i) 的 quenched 反例使 $\pi_{\rm ref}$ 不是逐实现上界，故 (ii) 只在参考族内部成立、不能当逐图定理；浓度假设未证（需 $\tau(A)$ 的 Efron–Stein 或局部树化 concentration）；$\sup\vert\partial_f^2\pi_{\rm ref}\vert=\mu^2$ 随 $\mu=c\kappa$ 增长，大 $c$ 侧浓度要求更强。(iii) 中 ER 全层 (VC) 为 $20/24$，另 $4$ 例 VC 某层失败仍 $R$ 递增，故 (ii) 是充分链非等价。$(L)$、$(U)$、Kahn、P1a 状态不变；本条只把 R2182-A(ii) 的 no-go 补成正面形态，并把主靶由两个独立浓度合并为一个 $\mathrm{Var}(f)$。

门：`research/finiten/r2185_shared_variance.py`；JSON `decycling_results/finiten/r2185_shared_variance.json`；日志 `logs/r2185_shared_variance.log`。KILL-GATE：不命中 KILL LIST 的"朴素二阶矩"（本条为参考族内参考量的方差界，非图间二阶矩）、"两块鞍点 annealed 形态"（不用鞍点）、"次可加加集中"（不用次可加）；库外同 R2183-A/R2184-A。（Δ行 @@DL@@，ΔB @@DB@@）
'''

LINE_LATEST = r'''最新 R = R2185-A。主靶：证 whp $\mathrm{Var}_{\mu_k}(f)\le C/n$（$\mu_k$ 均匀于 $\mathcal A_k$、$f$ 为树分量顶点占比），该单一浓度同时交付 $(U)$ 的 bulk 归约与 $(L)$ 的积分方程（R2185-A(ii)）；$(BL)$ 仍 `BLOCKED-BY-OPEN-CONJECTURE(Kahn)` 但只属该路线。'''

LINE_NET = r'''净结论：R2185-A 给 $\sup_f\vert\partial_f\pi_{\rm ref}\vert=\mu/e$、$\sup_f\vert\partial_f^2\pi_{\rm ref}\vert=\mu^2$，并证在 $\mathrm{Var}_{\mu_k}(f)=O(1/n)$ 下 (VC) 与 R2179-A(ii) 的积分方程同时成立——$(U)$ 与 $(L)$ 的正确耦合是共享二阶矩抑制，而非 R2182-A(ii) 已否的相加相消；精确枚举 $28$ 图给 ER 上 $n\mathrm{Var}(f)\le2.513$、$R_k$ 递增 $24/24$、$K_{a,b}$ 违例层 $\mathrm{Var}(f)\approx0.245$。R2184-A 的 $K_{a,b}$ 反例、R2183-A 的 Mason 适用域、R2182-A 的相消恒等式与 R2180/R2181 的口径限制全部保留。'''

LINE_NEXT = r'''下一动作：① 证 $\mathrm{Var}_{\mu_k}(f)\le C/n$ 的 concentration（$\tau(A)$ 与树分量尺寸分布的 Efron–Stein/Lovasz 局部引理，度有界加局部树化），以同时交付 (VC) 与 $(L)$ 积分方程；② 用 R2182-A(iii) 的单序列夹逼给累计 slack 的上界（配合 U-2 平方和插值剩余）；③ 把 bulk 抑制率 $e^{-0.425n}$（$c=3$）写成可证形态；④ 近侧三证书普适性与 3-连通核；⑤ 弱接触与 M2 的 $(B)$ 侧。文档统计见 §12 末。'''

REVIEW = r'''R2185 弧审稿（增量）：本弧把用户"$(U)$ 与 $(L)$ 高阶项相消"的直觉在 R2182-A(ii) 否决其相加形态后，补成可复核的正面形态——共享浓度；学术档次为结构澄清加锐常数，仍属条件性结果，未推进到 P1a 闭合。硬伤：① (ii) 的 Lipschitz 界作用于 $\mathbb E_{\mu_k}[\pi_{\rm ref}(f)]$，而 $\pi_{\rm ref}$ 只是 R2180-A 的 annealed fresh-$v$ 参考量，R2181-A(i) 已给 quenched 反例，故 (ii) 是参考族内部陈述，不是逐图定理；② $\mathrm{Var}(f)=O(1/n)$ 仅在 $n\le11$ 的 $24$ 个 ER 图上数值支持（$n\mathrm{Var}(f)\le2.513$），未给 concentration 证明，顶层 $\mu_k$ 测度退化处可能不服从；③ (VC) 在 ER 上全层成立 $20/24$，另 $4$ 例某层 VC 失败仍 $R$ 递增，故 (ii) 为充分链非等价，不能用 VC 失败反推浓度失败；④ $\sup\vert\partial_f^2\pi_{\rm ref}\vert=\mu^2$ 随 $\mu=c\kappa$ 增长，$c=10$ 时 $\mu\approx5$ 需 $\mathrm{Var}(f)\lesssim C/(25n)$，大 $c$ 侧浓度要求显著更强；⑤ 本条未给 $(U)$ 顶层 $\bar g_{K-1}\ge Ke^{-\beta^*}$ 与 $(L)$ 的 $\log N_K=o(n)$ 任何新上界，只压缩 bulk 与参考模型误差。升档路径：优先证 $\tau(A)$ 的 concentration 给出 $\mathrm{Var}_{\mu_k}(f)=O(1/n)$，则两侧同时升档、主靶合并为单标量 $\bar f(\kappa)$ 的积分方程加顶层比值；若浓度在顶层失效，须按 §2.4 的临界窗口分段处理。净判断：$(L)$、$(U)$、P1a 仍各自 `OPEN`。

'''


def replace_line(s, prefix, new, tag):
    lines = s.split('\n')
    hits = [i for i, l in enumerate(lines) if l.startswith(prefix)]
    assert len(hits) == 1, '%s hits=%d' % (tag, len(hits))
    lines[hits[0]] = new
    return '\n'.join(lines)


def replace_once(s, old, new, tag):
    assert s.count(old) == 1, '%s count=%d' % (tag, s.count(old))
    return s.replace(old, new, 1)


def main():
    cur = json.loads(io.open(FP, encoding='utf-8').read())
    s = io.open(P, encoding='utf-8', newline='').read()
    assert cur['lines'] == s.count('\n') and cur['bytes'] == len(s.encode('utf-8')), \
        'doc changed by another writer; abort'
    assert max(int(x) for x in re.findall(r'R(\d{4})', s)) == 2184
    os.makedirs(os.path.dirname(BK), exist_ok=True)
    shutil.copy2(P, BK)
    n0, b0, pipes0 = s.count('\n'), len(s.encode('utf-8')), s.count('|')

    anchor = '\n\n## 7 严格上界机器'
    assert s.count(anchor) == 1
    s = s.replace(anchor, '\n' + RBLOCK.strip('\n') + '\n' + anchor, 1)

    s = replace_line(s, '最新 R = R2184-A。', LINE_LATEST, '0.0 latest')
    s = replace_line(s, '净结论：', LINE_NET, '0.0 net')
    s = replace_line(s, '下一动作：', LINE_NEXT, '0.0 next')

    s = replace_once(s, '队首（2026-11-04 第二十二次改写）',
                     '队首（2026-11-04 第二十三次改写）', 'queue tag')
    s = replace_once(s,
                     r'队列：① 证 (VC) 的 ER concentration（$\mathrm{Var}_{\mu_k}(g)/\bar g_k\le1+\bar g_k/(k+1)$，R2184-A(iii)）以交付 $R_k$ 递增并把 $(U)$ 压到顶层单点，$c=6$ 先做 $\theta_{RS}$ 区间算术；',
                     r'队列：① 证 $\mathrm{Var}_{\mu_k}(f)\le C/n$ 的 concentration（R2185-A(ii)），以同时交付 (VC) 的 $(U)$ bulk 归约与 $(L)$ 的积分方程，$c=6$ 先做 $\theta_{RS}$ 区间算术；',
                     'queue item 1')

    a12 = '## 12 当前状态、依赖地图与下一步'
    assert s.count(a12) == 1
    s = s.replace(a12, REVIEW + a12, 1)

    rb = RBLOCK.strip('\n')
    dl = '+%d' % (rb.count('\n') + 1)
    db = '+%d' % len((rb + '\n').encode('utf-8'))
    assert s.count('@@DL@@') == 1 and s.count('@@DB@@') == 1
    s = s.replace('@@DL@@', dl, 1).replace('@@DB@@', db, 1)
    s = re.sub(r'本文统计：约 \d+ 行', '本文统计：约 %d 行' % s.count('\n'), s)

    assert s.count('|') == pipes0 and s.count('$') % 2 == 0
    assert '\r' not in s and '\t' not in s
    assert s.count('**R2185-A（') == 1 and s.count('最新 R = R2185-A') == 1
    io.open(P, 'w', encoding='utf-8', newline='').write(s)
    chk = io.open(P, encoding='utf-8', newline='').read()
    assert chk == s
    print('OK lines %d->%d (%+d) | bytes %d->%d (%+d) | R block (%s,%s) | pipes=%d dollars_even=%s'
          % (n0, chk.count('\n'), chk.count('\n') - n0,
             b0, len(chk.encode('utf-8')), len(chk.encode('utf-8')) - b0,
             dl, db, chk.count('|'), chk.count('$') % 2 == 0))
    print('backup ->', BK)


if __name__ == '__main__':
    main()
