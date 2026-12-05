# -*- coding: utf-8 -*-
"""Atomic document update for round R2379."""
import io
import shutil

DOC = r'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BACK = r'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-08_r2379.md'

A_RBLOCK = '### 2.5 三枚障碍与同源核'
A_001 = '### 0.1 对象与目标'
A_STATUS = '最新 R = R2378-A。P1a 未达成'
A_QHEAD = '当前队首（R2378-A 后）'
A_12 = '## 12 当前状态、依赖地图与下一步'

RBLOCK = r'''**R2379-A（(TE)/$\mathcal K$ 的 Gram 骨架在值级破产：对称化分解的精确因子与阈值；恒等式 `PROVED`，值级否证 `PROVED`）**：
(i) 精确分解（`PROVED`）：记 $N=\begin{pmatrix}Z_A&Z_1\\ Z&Z_B\end{pmatrix}$，则
$$T_c=Z_AZ_B-Z_1Z=\det\mathrm{sym}(N)+\frac{(Z_1-Z)^2}{4},\qquad \mathrm{sym}(N)=\begin{pmatrix}Z_A&\frac{Z_1+Z}{2}\\ \frac{Z_1+Z}{2}&Z_B\end{pmatrix}.$$
平方项逐系数非负，故 $T_c\ge0$ 等价于"$\det\mathrm{sym}(N)$ 被平方项补偿"，而非"$\mathrm{sym}(N)\succeq0$"。
(ii) 值级否证（新，`PROVED`）：$\det\mathrm{sym}(N)$ 不只在系数级有负项（R2352-A(v)），在 $t>0$ 的取值上也确实为负，且有精确因子分解：
$$K_4:\ \det\mathrm{sym}=-\frac{t(t+1)(16t^2-t-1)(16t^2+15t+4)}{4},\quad \Theta_2:\ \det\mathrm{sym}=-t(t+1)(2t+1)^2(t^2+t-1).$$
故 $t$ 超过阈值（$K_4$ 为 $\frac{1+\sqrt{65}}{32}\approx0.283$，$\Theta_2$ 为 $\frac{\sqrt5-1}{2}\approx0.618$）后 $\det\mathrm{sym}<0$；$K_4$ 在 $t=4$ 给 $-401\,600$ 而 $T_c=5\,444$，$\Theta_2$ 在 $t=4$ 给 $-30\,780$ 而 $T_c=1\,620$。
(iii) 判决（`PROVED`-no-go）：任何"Gram／PSD 骨架 + 小平方修正"的证明形态都不可能给出 $T_c\ge0$——平方项必须承担符号翻转（其量级与骨架同阶），不是修正项。此条同时解释了 R2374-A 的链搬移为何必须保持两副本的成对结构，而不能退化为单侧的 Gram 比较。
适用条件与残余：(i) 对一切图与形式 $t$ 成立；(ii) 的两图族只说明"存在值级负"，不是普遍下界；$\det\mathrm{sym}$ 的负值下界（相对 $T_c$ 的比值）未给。$\mathcal K$ 仍 `CONDITIONAL`，$(U)$ 未动，P1a 未达成。
门：本 R 的三图与 $\Theta_2$ 用 `u_gram_psd.class_polys` 精确整数系数计算，恒等式残差 $0$、因子分解由 sympy `factor` 给出；判别性 control：$t=1$ 时 $K_4$ 的 $\det\mathrm{sym}=-245$ 而 $T_c=44$。
(Δ行 +{DL}, ΔB +{DB})
'''

STATUS = r'''最新 R = R2379-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2379-A：$T_c$ 的对称化分解 $\det\mathrm{sym}(N)+\frac{(Z_1-Z)^2}{4}$ 精确成立，但 $\det\mathrm{sym}$ 在 $t>0$ 上确实取负且可精确分解（$K_4$ 阈值 $0.283$、$t=4$ 给 $-401\,600$ 对 $T_c=5\,444$；$\Theta_2$ 阈值 $0.618$、$t=4$ 给 $-30\,780$ 对 $1\,620$），故"Gram/PSD 骨架 + 小平方修正"的证明形态被判死。

路线状态：$\mathcal T$ 载体、$p_ap_b\ge p_n$、无条件+FKG、per-edge 归纳（R2378-A 封口）、Gram 骨架（本 R）均已判死。$\mathcal K$ 的现存正面资产：常数 $2$ 的链搬移（R2374-A）与两条普适单面不等式（R2377-A）。

下一步（§10.5 队首）：① $\mathcal K$ 的非归纳、非 Gram 形态（须让平方项承担符号翻转，等价于把 $T_c$ 写成两个大对象的差且差的符号由结构决定）；② 稳定 BP 不动点存在性下重建 P 扇率级参照；③ 正确 BP-Bethe 口径下 3-连通 R 结点的 $\mathrm{LS}_R$ 显号证书；④ 主矩阵非局部 $2$-jet 扰动。

文档统计：唯一权威 `随机图去环数.md`；行数与字节数以文件系统实时统计为准，不在正文自指。维护纪律见 §12.10。

'''

QHEAD = r'''当前队首（R2379-A 后）：① $\mathcal K$ 的非归纳、非 Gram 形态——平方项须承担符号翻转（$\det\mathrm{sym}$ 值级为负，R2379-A(ii)），故必须把 $T_c$ 写成"两个大对象的差且符号由结构决定"，候选为 $U$-边收缩格的跨分支相消（R2336-A(iii) 的平方积分义务）；② 在稳定 BP 不动点存在性下重建 P 扇率级参照，并以恒等式而非估计判 $\tilde F_B-F_B\equiv\sigma_B(\beta)$；③ 于正确 BP-Bethe 口径在 3-连通 R 结点给 $\mathrm{LS}_R$ 显号证书（R1725-E）；④ 主矩阵非局部 $2$-jet 扰动（并行诊断）。'''

REVIEW = r'''R2379 弧审稿结论（顶刊审稿人）：分解恒等式正确、值级否证成立。通过部分：$\det\mathrm{sym}$ 的精确因子分解把"Gram 骨架能否用"从系数级争议升级为值级判决——$K_4$ 在 $t=4$ 时骨架 $-401\,600$、平方项 $+4\cdot10^5$ 量级，说明平方项与骨架同阶，任何把平方项当"修正"的论证都会失效。硬伤两条：其一，(ii) 只给两图族，未给 $\det\mathrm{sym}$ 的负值下界，因此"平方项承担符号翻转"只是定性；其二，本弧没有给出任何替代载体，属排除型进展。升档路径：把 $\det\mathrm{sym}$ 的负值下界化为 $\det\mathrm{sym}\ge-c\,T_c$ 的比值判据（$c$ 为图族常数），若某族 $c<1$ 则"骨架 + 系数修正"仍有希望；否则必须完全放弃 Gram 形态。改进以比值判据通过审查为准。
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
    assert final.count('R2379-A') >= 3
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
