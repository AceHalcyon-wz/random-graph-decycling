import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2034.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2034-A（$\Delta$ 的四分解与"连接形"恒等式：MTP 改写为三顶点连通不等式；相邻性在系数级的必要性 D-324；拟阵级 no-go D-325）.**
(i) 四分解（`PROVED`）：设 $e=uv,f=vw$ 共享恰一个端点，$e,f$ 之外的边权符号化，则
$$\Delta_{ef}=b_e b_f-ac,\qquad a=Z_{G/ef},\ c=Z_{G-e-f},\ b_e=Z_{(G/e)-f},\ b_f=Z_{(G/f)-e}.$$
证明：按 $e,f$ 是否在森林中四分类得 $Z_G=a+b_e+b_f+c$、$Z_{G/e}=a+b_e$、$Z_{G/f}=a+b_f$，代入定义即得。门 $22/22$（$K_4,C_4,K_{3,3},W_4,P_5$、哑铃、$K_{1,4}$ 的相邻对与 $14$ 个随机图相邻对，逐单项相等）。
(ii) 连接形恒等式（`PROVED`）：设 $H=G-e-f$、$Z=Z_H$、$R^{xy}$ 为 $H$ 中连接 $x,y$ 的森林权和、$D=R^{uvw}$，则
$$\Delta_{ef}=R^{uv}R^{vw}+Z\,R^{uw}-2Z\,D.$$
证明：由定义 $b_e=Z-R^{uv}$、$b_f=Z-R^{vw}$、$c=Z$；而 $a$ 由容斥给出 $a=Z-R^{uv}-R^{vw}-R^{uw}+2D$（连接 $u{\sim}v$ 与 $v{\sim}w$ 的三个两两交、三交都等于 $D$）；代入 (i) 化简。门 $16/16$（$K_4,C_4,W_4,K_5$ 与 $12$ 个随机图的相邻对）。
(iii) 概率形（`PROVED`，同一恒等式的重写）：令 $X=\mathbf 1[u{\sim}v]$、$Y=\mathbf 1[v{\sim}w]$、$C=\mathbf 1[u{\sim}w]$ 取在 $H$ 的森林测度（$e,f$ 权 $1$、其余权 $x$），则 $D=XY$ 且
$$\Delta_{ef}(x)/Z^2=\mathbb E[X]\mathbb E[Y]+\mathbb E[C]-2\mathbb E[XY].$$
故 MTP 等价于：**任意图 $H$ 与任意三点 $u,v,w$** 有 $R^{uv}R^{vw}+Z R^{uw}\succeq 2Z R^{uvw}$；主靶的"边对/3-连通核"形态被换成"顶点三元组"形态，且不再要求三点相邻。
(iv) 相邻性的必要性（D-324）：$K_4$ 的三个不相邻（完美匹配）对各有恰一个负单项（全四元单项 $-2$），$K_{3,3}$ 的不相邻对有 $20$ 个负单项；但同一批图在 $200$ 组随机正权下 $\Delta>0$（最小值 $K_4$ 为 $0.002$、$K_{3,3}$ 为 $0.006$）。故系数级非负确需"共享恰一个端点"，而值级不等式在不相邻对上亦可成立，两者不可互换（R2012-A 的塌缩链只依赖系数级，不受影响）。
(v) 拟阵级 no-go（D-325）：把 (i) 的 $\Delta$ 搬到抽象拟阵，Fano $F_7$ 与 $F_7^{\ast}$ 的**全部 $21$ 对**都有负系数（最小 $-2$，位于 $5$ 元单项），随机 GF(2) 拟阵有部分负对（$19/120$、$12/168$、$24/224$、$50/288$），而均匀拟阵 $U_{r,n}$（$r\le4,n\le6$）全部对非负。故不存在纯拟阵证明，共享端点这一图论事实不可去。
(vi) 判否（D-326）：乘积加强 $R^{uv}R^{vw}R^{uw}\succeq ZD^2$ 为假（$K_5$ 相邻对，最小系数 $-2$），故 (ii) 不能由三项 AM–GM 型逐项非负推出。
状态：(i)(ii)(iii) `PROVED`（各含门）；(iv)(v)(vi) 为含显式反例的判决；MTP 仍 `CONJECTURAL`，纸面口改写为三连通不等式；主靶不变。(@@DL@@ 行，@@DB@@ B)

'''

REVIEW = r'''**R2034-A 弧审稿结论（连接形恒等式）.**
档次：把 MTP 从"边对加 3-连通核"改写为"任意图任意三点的三连通不等式"，属目标形态级重构（归约对象从图对降为三元组，绕开 3-连通孤岛）；若该不等式获证则 $(BL^+)/(BL)/(SUP)/(TP^{\partial})$ 全线由塌缩定理落地。
硬伤清单：(1) 三连通不等式未证；且 (iii) 的逐对括号在 $F_1\ne F_2$ 时可负（$0+1-2=-1$），"逐对非负"路线不通（本弧自查）；(2) (iv) 表明系数级与值级在不相邻对上分离，值级证明不能替代 MTP；(3) D-325 排除拟阵级论证，可用结构只剩"共享端点"，尚无框架；(4) 连接形门仅 $16$ 例。
升档路径：① 按 $H$ 的块分解/2-和分解三类点分布（三点落在至多三块），把三连通不等式归约到更小的同类实例；② 用 (iii) 的期望形改写为"连接事件的负相关缺陷被第三点连接质量支配"，试以 Lorentzian/混合判别式判据取证；③ 两轮无进展则按 §12.6 的丙路径收束。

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
    assert '|' not in blk
    lines = t.split('\n')
    assert lines[6].startswith('最新 R = R2033-A'), lines[6][:40]
    old_frontier = lines[6]
    # 1) R block before section 6
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    # 2) review block at end of 11.6 (before the section-12 heading)
    pos = t.find('\n## 12 ')
    assert pos > 0
    assert t.count('\n## 12 ') == 1
    t = t[:pos + 1] + REVIEW + t[pos + 1:]
    # 3) frontier block update
    frontier = old_frontier.replace('最新 R = R2033-A', '最新 R = R2034-A')
    ins_old = '（R2033-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '$\\Delta$ 的四分解 $\\Delta_{ef}=b_eb_f-ac$ 与连接形恒等式 $\\Delta_{ef}=R^{uv}R^{vw}+ZR^{uw}-2ZR^{uvw}$（MTP 等价改写为任意图任意三点的三连通不等式；D-324 相邻性在系数级必要；D-325 拟阵级 no-go；D-326 乘积加强判否；R2034-A）；')
    stats_old = '文档统计：2933 行 / 703074 B。'
    assert frontier.count(stats_old) == 1
    frontier = frontier.replace(stats_old, '文档统计：@@L@@ 行 / @@B@@ B。')
    t = t.replace(old_frontier, frontier)
    # 4) queue line append
    q_old = 'R1933-A 的增量不等式降为 MTP 的推论支路。）'
    assert t.count(q_old) == 1
    q_new = 'R1933-A 的增量不等式降为 MTP 的推论支路；2026-10-31 二次改写：R2034-A 的三顶点连接形把队首①换为三连通不等式 $R^{uv}R^{vw}+ZR^{uw}\\succeq2ZR^{uvw}$ 的纸面证明，②③降为其替代读法与门扩张。）'
    t = t.replace(q_old, q_new)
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
    assert '\r' not in t
    io.open(DOC, 'w', encoding='utf-8', newline='\n').write(t)
    print('WRITTEN %d -> %d (+%d), %d -> %d (+%d)' % (old_lines, L, L - old_lines, old_bytes, B, B - old_bytes))
    print('checks', t.count('@@'), t.count('|'), t.count('$$') % 2, t.count('R2034-A'))


if __name__ == '__main__':
    main()
