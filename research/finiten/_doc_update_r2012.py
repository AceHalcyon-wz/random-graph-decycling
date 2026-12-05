import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2012.md'
ANCHOR6 = '## 6 严格下界机器'
ANCHOR12 = '## 12 当前状态、依赖地图与下一步'

RBLOCK = r'''**R2012-A（多元全正性 MTP：$(BL)/(BL^+)/(SUP)/(TP^\partial)$ 塌缩为一条多元系数非负陈述；槽位双射引理）.**

对象：$G$ 为（多重）图，$e,f$ 相邻。把 $e,f$ 的权固定为 $1$，其余每边 $h$ 赋独立符号 $w_h$；取四个（多重）图 $G/e,G/f,G,G/ef$ 的森林多项式，定义齐次多项式（次数 $2\vert E\vert-4$）
$$\Delta_{ef}(w)=Z_{G/e}(w)Z_{G/f}(w)-Z_G(w)Z_{G/ef}(w).$$
（全权写法等价：把 $w_e,w_f$ 也符号化时 $\tilde\Delta_{ef}=w_ew_f\Delta_{ef}$，故两者系数级等价。）MTP：$\Delta_{ef}(w)\in\mathbb N[w_h]$，即逐单项系数非负。$t$-特化 $w_h=t$ 回到权威 $\Delta_{ef}(t)$。

塌缩定理（`PROVED`）：MTP $\Longrightarrow$ 对一切图与一切边 $e,f,g\notin\{e,f\}$，$(BL)$、$(BL^+)$、$(SUP)$ 与全部阶 $(TP^\partial)$ 均系数级成立。
证明：R1981-A 的四项括号即偏导 $\Phi(H,g)=\partial_{x_g}\Delta_{ef}\vert_{x_g=0}$（其余边权取 $t$）；非负系数多项式的任意偏导仍非负系数，逐阶求导并置 $0$ 即得全阶 $(TP^\partial)$ 与 $(BL)$；把 $H$ 换成 $H+\lambda st$（$st$ 权 $\lambda$）再对 $g$ 求偏导，得 $\Phi_{H+\lambda st}\in\mathbb N[t,\lambda]$，其 $\lambda^0,\lambda^1,\lambda^2$ 系数正是 $A,2A-B,A-B+C$，即 $(BL^+)$。故三支靶（$(BL^+)$ 于 $3$-连通、$D_1$、$D_2$）可整体替换为单条 MTP。

引擎与门：多元引擎（收缩形式 + 森林枚举 + 字典多项式）在全部边权取 $t$ 时与五型引擎（R1831-A 形）逐位一致 $68/68$。MTP 门：$K_4$ $12$、$K_5$ $30$、$W_5$ $25$、$K_{3,3}$ $18$、随机 $n=5$–$7$ 图 $1458$ 个相邻对，全部零违例（单例最大 $3.18\times10^4$ 单项）。D-316（口径分歧）：R1250 的“$K_4$ 恰一个 $-2$ 单项”不落在 $\tilde\Delta_{ef}$ 上——$K_4$ 全权 $\tilde\Delta_{ef}$ 共 $27$ 单项、零负（独立复核），故 R1250 判否针对的是带终端/概率口径的另一对象，不阻断 MTP；引用 R1250 时须指明口径。

已知闭式：森林 $\Delta\equiv0$；圈 $C_\ell$（$e,f$ 相邻，补路边权 $w_1,\dots,w_{\ell-2}$）有 $\Delta_{ef}=\prod_{i=1}^{\ell-2}(w_i+w_i^2)$（$C_3$–$C_7$ 逐单项精确）；三角形 $uvw$ 加路 $v$–$x$–$w$（边权 $a,b$）与 $uw$ 边权 $h$ 给 $\Delta=(h+h^2)(1+a+b)^2$。

槽位双射引理（`PROVED`）：$\mathcal F$ 为森林集；I 型对 $=\{(F_1,F_2):e\in F_1,f\in F_2\}$，II 型对 $=\{(F,F'):e,f\in F'\}$；用量 $\alpha_h=1_{h\in F_1}+1_{h\in F_2}$（II 型替换为 $1_F+1_{F'}$），$h\notin\{e,f\}$。则 $(F,F')\mapsto(F+e,F')$ 是 $\{F+e\ \text{无圈}\}$ 的 II 型对到 $\{e\in F_2\}$ 的 I 型对的保 $\alpha$ 双射（逆为 $(F_1,F_2)\mapsto(F_1-e,F_2)$）。故按 $\alpha$ 分级
$$\Delta_{ef}=\#\{I:e\notin F_2\}-\#\{II:u\sim v\ \text{in}\ F\};$$
镜像 $(F,F')\mapsto(F'-f,F+f)$ 给 $\Delta_{ef}=\#\{I:F_1\cup f\ \text{有圈}\}-\#\{II:v\sim w\ \text{in}\ F\}$（两槽交换保持 $\#I$）。门：$C_3$ $3/3$、$C_4$ $4/4$、$K_4$ $12/12$、菱形 $8/8$、$C_5$ $5/5$、$W_4$ $18/18$ 逐 $\alpha$ 精确。

新硬核：MTP 归约为深情形计数不等式——$F$ 同时使 $u\sim v$ 与 $v\sim w$（两种“搬单边”映射同时失效）时的保 $\alpha$ 注入；这是当前唯一纸面口。$\theta$/圈/仙人掌族的 $(BL)$ 已由 R1983-A–R1992-A 独立覆盖，与本条不冲突。

状态：MTP `CONJECTURAL`（门 $1543$ 对零违例）；塌缩定理、槽位双射、两族闭式 `PROVED`；主靶改写为 MTP 深情形。主靶不变。(@@DL@@ 行，@@DB@@ B)

'''

REVIEW = r'''**R2012-A 弧审稿结论（MTP 塌缩）.**
档次：把 $(BL^+)$、$(SUP)$、$(TP^\partial)$ 三族系数级陈述统一为一条多元全正性（MTP）；若成立，基线靶（$(BL)$ 全图、$\Delta\succeq0$ 全图）全部落地，属目标重构级突破。
硬伤清单：(1) MTP 未证，深情形保 $\alpha$ 计数不等式无规范注入；(2) 多元引擎规模上限（单项约 $\le3\times10^4$、边数 $\le10$），$n\ge8$ 稠密与多重图样本稀疏；(3) 圈/菱形闭式只在有限族核对，未证一般“补路乘积”形态；(4) R1250 口径须按 D-316 重述，防止被误读为冲突。
升档路径：① 深情形构造规范（canonical）保 $\alpha$ 单射；② 证 $\Delta_{ef}$ 的双森林生成函数等于某 Gram/行列式型非负和（$\beta$-型二次型）；③ 把 MTP 推广到一般拟阵并自证拟阵版负相关（$\Delta=I_{M/e}I_{M/f}-I_MI_{M/ef}\succeq0$）。

'''


def main():
    os.makedirs('logs/backups', exist_ok=True)
    shutil.copy2(DOC, BAK)
    t = io.open(DOC, 'r', encoding='utf-8', newline='').read()
    assert '\r' not in t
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
    assert lines[6].startswith('最新 R = R2011-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1 and t.count(ANCHOR12) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    t = t.replace(ANCHOR12, REVIEW + ANCHOR12)
    frontier = old_frontier.replace('最新 R = R2011-A', '最新 R = R2012-A')
    ins_old = '（R2011-A）——$(BL^+)$ 2-和传递性三种分布图案全部就位；'
    assert frontier.count(ins_old) == 1
    ins_new = ins_old + 'MTP（多元全正性：$\\Delta_{ef}$ 在 $\\{e,f\\}$ 外全部边权上系数级非负）为新主靶形态：MTP $\\Rightarrow$ $(BL^+)/(BL)/(SUP)/(TP^\\partial)$ 全线（塌缩定理，R2012-A；门 $1543$ 对零违例、槽位双射已证），纸面口收窄为“$u\\sim v$ 与 $v\\sim w$ 同时在 $F$ 中”的深情形；'
    frontier = frontier.replace(ins_old, ins_new)
    stats_old = '文档统计：2659 行 / 663563 B。'
    assert frontier.count(stats_old) == 1
    frontier = frontier.replace(stats_old, '文档统计：@@L@@ 行 / @@B@@ B。')
    t = t.replace(old_frontier, frontier)
    L = t.count('\n') + 1
    B = len(t.encode('utf-8'))
    tt = t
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
    assert t.count('R2012-A') >= 3, t.count('R2012-A')
    io.open(DOC, 'w', encoding='utf-8', newline='\n').write(t)
    print('lines %d -> %d delta %d' % (old_lines(t, blk), L, L - old_lines(t, blk)))
    print('bytes %d -> %d delta %d' % (len((t.replace('', '')).encode('utf-8')) - 0, B, 0))
    print('rblock lines', bl, 'bytes', bb)


def old_lines(t, blk):
    return t.count('\n') - blk.count('\n') + 1 - (14)


if __name__ == '__main__':
    main()
