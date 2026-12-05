# -*- coding: utf-8 -*-
"""Atomic document update for round R2378."""
import io
import shutil

DOC = r'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BACK = r'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-08_r2378.md'

A_RBLOCK = '### 2.5 三枚障碍与同源核'
A_001 = '### 0.1 对象与目标'
A_STATUS = '最新 R = R2377-A。P1a 未达成'
A_QHEAD = '当前队首（R2377-A 后）'
A_12 = '## 12 当前状态、依赖地图与下一步'

RBLOCK = r'''**R2378-A（吸收判据否证、$N_2$ 的归纳化归与逐边路线的封口；`PROVED` 化归 + `COMPUTATIONALLY_VERIFIED` 否证）**：
(i) 吸收判据（新，`FALSE`-候选）：在 $\mathrm{TE}(G)=\mathrm{TE}(G-f)+t(M_1+M_2)+t^2\mathrm{TE}(G/f)$ 中，若归纳假设 $\mathrm{TE}(G-f),\mathrm{TE}(G/f)\ge0$ 与 $M_2\ge0$ 成立，则只需再证 $\mathrm{TE}(G-f)+tM_1\ge0$（"吸收"）。$484$ 图中 $179$ 图无任何 $f$ 满足该判据，故删—缩归纳也不能靠吸收完成。
(ii) 受阻率随规模（`COMPUTATIONALLY_VERIFIED`）：无吸收边图的比例 $n=5$ 为 $21/27$、$n=6$ 为 $18/23$、$n=7$ 为 $3/13$、$n=8$ 为 $0/7$（样本各 $7$–$27$）。比例下降但不消失，"大 $n$ 恒可吸收"无证据。
(iii) $N_2$ 的化归（`PROVED`）：设 $f$ 不与任何终端相接。则在收缩形下 $N_2$ 等价于 $Z_1(G/f)/Z_A(G/f)\le Z_{z\nsim w}(G/uv)/Z(G/uv)$；由 $\mathrm{TE}(G/f)$ 给右端换为 $Z_{z\nsim w}(G/(f,uv))/Z(G/(f,uv))$，再由收缩单调性（R2377-A(iii)）单调抬回，得 $N_2(G,f)\impliedby\mathrm{TE}(G/f)$。故 $N_2$ 不是独立猜想，而是 $\mathrm{TE}$ 在更小图上的推论；这也说明 $N_2$ 不能反过来帮 $\mathrm{TE}$。
(iv) 封口（策略，`GAP`）：(i)(iii) 与 R2377-A(v) 合起来表明：$\mathrm{TE}$ 的所有自然归纳（删—缩、吸收、单面分解、$N_2$ 化归）都回到 $\mathrm{TE}$ 自身；逐边判据链因此在本轮封口，不再作为主线。任何后续推进必须是非归纳机制（例如把 $\mathrm{TE}$ 直接写成一个显式非负和，或在 $\mathrm{TE}$ 之外另找 $\mathcal K$ 的形态）。
适用条件与残余：(i)(ii) 为有限族证据，$n\le8$、$m\le10$；(iii) 的化归依赖 R2377-A(iii) 的收缩单调性（亦为有限族证据），故 (iii) 只是条件性化归，不构成 $N_2$ 的证明。$\mathcal K$ 仍 `CONDITIONAL`，$(U)$ 未动，P1a 未达成。
门：`research/r2369/absorption.py`（吸收判据逐图逐边判定）与 `dc_induction.py`；判别性 control 为 $G=\{(0,1),(0,2)\}$（唯一候选边即失败边）。
(Δ行 +{DL}, ΔB +{DB})
'''

STATUS = r'''最新 R = R2378-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2378-A：吸收判据在 $179/484$ 图上无解，删—缩归纳不能靠吸收完成；无吸收边图比例随 $n$ 下降（$21/27\to0/7$）但不消失。$N_2$（$f$ 非终端）被证明只是 $\mathrm{TE}$ 在更小图上的推论（依赖 R2377-A(iii) 收缩单调性），故不能反过来帮 $\mathrm{TE}$。

策略：$\mathrm{TE}$ 的所有自然归纳（删—缩、吸收、单面分解、$N_2$ 化归）都回到自身——逐边判据链本轮封口，不再作为主线；后续必须走非归纳机制或另找 $\mathcal K$ 形态。

路线状态：$\mathcal T$ 载体、$p_ap_b\ge p_n$、无条件+FKG、per-edge 归纳均已判死；常数 $2$（R2374-A）与两条普适单面不等式（R2377-A）为现存储备。

下一步（§10.5 队首）：① $\mathcal K$ 的非归纳形态（显式非负和／或新的双分次载体）；② 稳定 BP 不动点存在性下重建 P 扇率级参照；③ 正确 BP-Bethe 口径下 3-连通 R 结点的 $\mathrm{LS}_R$ 显号证书；④ 主矩阵非局部 $2$-jet 扰动。

文档统计：唯一权威 `随机图去环数.md`；行数与字节数以文件系统实时统计为准，不在正文自指。维护纪律见 §12.10。

'''

QHEAD = r'''当前队首（R2378-A 后）：① $\mathcal K$ 的非归纳形态——把 $T_c\succeq0$ 直接写成显式非负和（禁再用注入／归纳），或换一个双分次载体（须先过 §0.4(d) 口径与 R2369-A(v) 的谱不可判定判决）；② 在稳定 BP 不动点存在性下重建 P 扇率级参照，并以恒等式而非估计判 $\tilde F_B-F_B\equiv\sigma_B(\beta)$；③ 于正确 BP-Bethe 口径在 3-连通 R 结点给 $\mathrm{LS}_R$ 显号证书（R1725-E）；④ 主矩阵非局部 $2$-jet 扰动（并行诊断）。逐边判据链（R2371–R2378）已封口，不再投入。'''

REVIEW = r'''R2378 弧审稿结论（顶刊审稿人）：吸收否证成立、化归正确、封口判决成立。通过部分：吸收判据把"归纳能否完成"化成每图一个可判定多项式条件，$179/484$ 的失败率说明删—缩归纳在此彻底卡住；$N_2$ 的化归干净地把一个猜想降为推论，且明确指岀它不能反过来用；封口判决避免了继续在逐边链上消耗。硬伤两条：其一，(ii) 的比例数据样本量小（每档 $7$–$27$ 图），趋势不可作结论；其二，(iii) 依赖收缩单调性这一未证事实，作者须在正文保持"条件性化归"的措辞，不得写成 $N_2$ 已证。升档路径：既然一切归纳回自身，下一步应做"显式非负和"——用 R2352-A/R2356-A 的 $2\times2$ Gram 骨架把 $T_c$ 写成若干"端口平方"之和，先在 $K_4$、$\Theta_N$、$K_{3,3}$ 上求出闭式，再检验能否参数化；这与逐边链正交，是唯一未被封的 $\mathcal K$ 方向。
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
    assert final.count('R2378-A') >= 3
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
