import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1977.md'
ANCHOR6 = '## 6 严格下界机器'
ANCHOR12 = '## 12 当前状态、依赖地图与下一步'

RBLOCK = r'''**R1977-A（壳的双变量二次结构：$(BL)$ 等价于权 $x=1$ 处导数非负；$\tau$ 门 $253/253$；$D_1/D_2$ 拆分判否）.**

设 $g\notin E(X)$、$g\ne uw$（即 $(BL)$ 定义域），$e=uv$、$f=vw$。给 $g$ 权 $x$、其余边权 $t$，则逐边权线性的删–缩 $Z_{(X+xg)/Y}=Z_{X/Y}+xt\,Z_{(X+g)/(Y\cup\{g\})}$（$Y\subseteq\{e,f\}$，右边是 $X/g$ 上的同标号图）给出精确的双变量恒等式
$$\Delta_{ef}(X+xg)=\Delta_{ef}(X)+xt\,\tau_{ef;g}(X)+x^2t^2\,\Delta_{ef}(X/g),$$
$$\tau_{ef;g}=Z_{X/e}Z_{X/fg}+Z_{X/eg}Z_{X/f}-Z_XZ_{X/efg}-Z_{X/g}Z_{X/ef}.$$
条件 $g\ne uw$ 不可去：$g=uw$ 时 $e,f$ 的像在 $X/g$ 中平行，$x^2$ 系数变为 $t^2Z_{X/eg}Z_{X/fg}$（R1958-A 退化面在双变量坐标下的同一现象）。门：$x=0,1,2,3$ 的整数森林计数逐位比对 $117/117$（$x=2,3$ 是实质二次检验）；退化带 $g=uw$ 对照失败 $2/32$。

推论：$q_k(x):=[t^{2n-4-k}]\Delta_{ef}(X+xg)=H_k(X)+xC_k+x^2H_k(X/g)$、$C_k=[t^{2n-5-k}]\tau_{ef;g}$，于是（$H=X+g$）
$$S_k=H_k(H)-H_k(H-g)+H_k(H/g)=q_k'(1)=C_k+2H_k(X/g),$$
即 $(BL)\iff\partial_x\Delta_{ef}(X+xg)\vert_{x=1}\succeq0$；并得 $(BL)\Leftarrow[\tau\succeq0]+[\Delta(X/g)\succeq0]$（后者是 $n-1$ 顶点归纳项）。相容性：$C_0=\tfrac12N(X)N(X/g)$（$\tau$ 顶系数 $=2\sqrt{H_0(X)H_0(X/g)}$，门 $90/90$），与 R1975-A 的 $S_0=\tfrac12N(X+g)N(X/g)$ 逐字一致；$k=1$ 的 $C_1$ 即 R1976-A 的 $B_c$。

路线判决：$\tau_{ef;g}=D_1+D_2$，$D_1=Z_{X/e}Z_{X/fg}-Z_XZ_{X/efg}$（$X+g$ 上的 $(1,2)$ 集 Plücker 差）、$D_2=Z_{X/eg}Z_{X/f}-Z_{X/g}Z_{X/ef}$（$X/g$ 上的配对差）。$D_1\succeq0$ 假 $24/342$、$D_2\succeq0$ 假 $81/342$（负系数自 $t^1$ 起、首项 $-1$），故第二壳不能拆成两条独立负相关；$(BL)$ 的正性必须来自 $D_1+D_2$ 的相消，与 R1809-A/R1935-A 的“逐项非负”型判否同族。

门：$\tau\succeq_{\rm coeff}0$ $253/253$（$n=5$–$8$；值级 $t\in\{\frac13,1,2,\frac52,4\}$ 同门）；$C_1=B_c\ge0$ 在 $(BL)$ 定义域合并 $677$ 例零负（本弧 $328/0/36$、前批 $349/0/40$；R1976-A 的 $177/177$ 未过滤两端点 $g$，不作定义域门）。状态：双变量恒等式、$q_k$ 二次性、$(BL)\iff q_k'(1)\succeq0$、$C_0$ 公式 `PROVED`；$\tau\succeq0$ `CONJECTURAL`（新子靶：$(1,2)$ 集混合项）。局限：$\tau$ 门只到 $n\le8$；第 $\ge3$ 壳仍缺 $\tau_3$ 表述。主靶不变。(@@DL@@ 行，@@DB@@ B)

'''

REVIEW = r'''**R1977 对抗审查（壳的双变量二次结构与 $\tau$ 混合行列式）.**

档次：把 $(BL)$ 的逐壳族统一为同一多项式 $\partial_x\Delta_{ef}\vert_{x=1}$ 的系数非负，并把第二壳的全部困难压到新对象 $\tau_{ef;g}$（顶系数已证、$253/253$ 门）；同时判死“$\tau$ 拆成两条独立负相关”的自然路线。属路线级净增（无限族 $\to$ 一条导数不等式），但 $\tau\succeq0$ 未证，$(BL)$ 仍开。
硬伤：① 双变量恒等式依赖 $g\ne uw$，两端点 $g$ 给出不同 $x^2$ 系数，推论必须带定义域限制；② $(BL)\Leftarrow[\tau\succeq0]+[\Delta(X/g)\succeq0]$ 是充分路线而非等价，未排除 $\tau$ 有负系数而 $S_k$ 仍非负的可能；③ $\tau$ 门只到 $n\le8$ 随机样本，值级门不构成系数级证据链；④ $D_1/D_2$ 判否只否定“各自非负”的分解形态，不排除与别的项重新组合；⑤ 双变量恒等式的库外先例未定向检索（查询词：forest polynomial contraction Plücker mixed determinant；arboreal gas edge weight quadratic；independence polynomial log-supermodularity）。
升档路径：① 按 $g$ 与 $\{e,f\}$ 的相对位置分类（$g$ 接终端、$g$ 在中点邻域外、$g$ 与 $e,f$ 成三角形）逐类证 $\tau\succeq0$ 的 $(1,2)$ 情形，入口是注入；② 若 $\tau\succeq0$ 太强，直接证“相消版”$S_k\succeq0$：把 $D_1+D_2$ 合成单个 Plücker 型括号并找符号反转配对；③ 把 $(BL)\iff\partial_x\Delta\vert_{x=1}\succeq0$ 与 $\tau$ 语言回写到 $\Phi$ 的两图版本（$B$-引理），检验标记转移态上是否有 $\tau$ 的类比。

'''


def main():
    os.makedirs('logs/backups', exist_ok=True)
    shutil.copy2(DOC, BAK)
    t = io.open(DOC, 'r', encoding='utf-8', newline='').read()
    assert '\r' not in t
    old_lines = t.count('\n') + 1
    old_bytes = len(t.encode('utf-8'))
    bl = bb = 0
    for _ in range(30):
        blk = RBLOCK.replace('@@DL@@', str(bl)).replace('@@DB@@', str(bb))
        nl, nb = blk.count('\n'), len(blk.encode('utf-8'))
        if (nl, nb) == (bl, bb):
            break
        bl, bb = nl, nb
    blk = RBLOCK.replace('@@DL@@', str(bl)).replace('@@DB@@', str(bb))
    assert '@@' not in blk
    lines = t.split('\n')
    assert lines[6].startswith('最新 R = R1976-A')
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    assert t.count(ANCHOR12) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    t = t.replace(ANCHOR12, REVIEW + ANCHOR12)
    assert t.count(old_frontier) == 1
    frontier = old_frontier.replace('最新 R = R1976-A', '最新 R = R1977-A')
    gate_old = '（$177/177$；R1976-A）；'
    assert frontier.count(gate_old) == 1
    gate_new = ('（$177/177$；R1976-A；$(BL)$ 定义域重跑 $677$ 例零负，R1977-A）；'
                '壳的双变量二次结构 $\\Delta_{ef}(X{+}xg)=\\Delta_{ef}(X)+xt\\tau+x^2t^2\\Delta_{ef}(X/g)$ '
                '与 $(BL)\\iff\\partial_x\\Delta\\vert_{x=1}\\succeq0$（$S_k=C_k+2H_k(X/g)$），'
                '$\\tau\\succeq0$ 门 $253/253$，而 $D_1/D_2$ 两条独立负相关拆分判否（R1977-A）；')
    frontier = frontier.replace(gate_old, gate_new)
    stats_old = '文档统计：2203 行 / 587421 B。'
    assert frontier.count(stats_old) == 1
    frontier = frontier.replace(stats_old, '文档统计：@@L@@ 行 / @@B@@ B。')
    t = t.replace(old_frontier, frontier)
    L = t.count('\n') + 1
    B = len(t.encode('utf-8'))
    for _ in range(40):
        tt = t.replace('@@L@@', str(L)).replace('@@B@@', str(B))
        L2 = tt.count('\n') + 1
        B2 = len(tt.encode('utf-8'))
        if (L2, B2) == (L, B):
            break
        L, B = L2, B2
    t = tt
    assert '@@' not in t
    assert t.count('|') == 0
    assert t.count('$$') % 2 == 0
    io.open(DOC, 'w', encoding='utf-8', newline='\n').write(t)
    print('lines %d -> %d delta %d' % (old_lines, L, L - old_lines))
    print('bytes %d -> %d delta %d' % (old_bytes, B, B - old_bytes))
    print('rblock annotation', bl, bb)
    print('rblock count', t.count('R1977-A'), 'review count', t.count('R1977 对抗审查'))


if __name__ == '__main__':
    main()
