import io, shutil

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_rev1962.md'
ANCHOR = '## 12 当前状态、依赖地图与下一步'

REVIEW = r'''**R1962 对抗审查（R1958–R1962 弧：第二壳电学化与不相交退化类闭合）.**

档次：本弧把相邻对 Kahn 的第二壳（GAP-93）从"无偏森林计数不等式"（R1763-A）改写为**电学闭式** $H_1=A[Q_e+Q_f]-B[Q_G+Q_{ef}]$（$Q=\tau_2/\tau$ 由 RSW 电阻公式精确给出），给出可检验的比值门 $40/21$（$K_4$ 取等）与 $H_0(Q_e+Q_f)\ge B\vert\Delta Q\vert$；同时把第二壳推广到任意边对，在不相交分支的退化类（$u_e(f)=0$，含 $K_n$ 对边与等势胶合类）由平方和闭合（$H_1=4\tau\tau_d/(n^2(n-2)^2)$ 于 $K_n$ 对边，$n=4..8$ 全为精确平方）。另修正一处缩边终端 labeling 假警报（R1958-A，锥辐条伪负值 $t^{10}$ 系数 $-22$）。作为"机制换轨 $+$ 窗口收窄"是净增；对 P1a 主链仍限于 $(L)$ 分支。
硬伤：① $40/21$ 比值门无证明，$K_4$ 取等只说明所测样本的最优性，不说明普适性；其等价形式系于 $\Delta Q<0$，而次模类的普适性只在 $n=5$ 穷举与随机样本上验证（R1962-A）。② 电学路线止于第 $2$ 壳：第 $3$ 壳起需要 $\tau_3$，行列式类恒等式只访问 $\prod_C\vert C\vert$-加权计数（R1753-A），故对全 shell 的系数级 Kahn 不给新杠杆。③ 文献输入（RSW 公式、Lemma 4.7、$H_0=\tau^2u_e(f)^2$、转移电流）是外部定理，本弧只做归一化与门，未独立复核其证明。④ 不相交分支的非退化类完全开，超模/次模分工只在 $390$ 例上观测。
升档路径：① 证 $40/21$ 门或给反例族（应力测试已做：$K_4$ book 图 $k=1..6$ 比值 $1.905,2.519,3.314,4.179,5.078,5.996$ 单调上升，未见下压）；② 沿 Hu 的 Sherman–Morrison 路线去掉 Lemma 4.4 的 $u_e(f)=0$ 假设，写 $\Delta Q$ 的一般电学式（应含 $u_e(f)$ 的一阶项），若成立则 H1-DOM 变为纯电学不等式；③ 第 $3$ 壳改用 R1763-A 的 $\sigma$ 记号（无偏 $3$-森林计数）寻找 $H_2\ge0$ 的 $\tau_2$-型半电学闭式。

'''


def main():
    shutil.copy2(DOC, BAK)
    t = io.open(DOC, 'r', encoding='utf-8', newline='').read()
    assert '\r' not in t
    old_lines = t.count('\n') + 1
    old_bytes = len(t.encode('utf-8'))
    assert t.count(ANCHOR) == 1
    t = t.replace(ANCHOR, REVIEW + ANCHOR)
    stats_old = '文档统计：2082 行 / 565261 B。'
    assert t.count(stats_old) == 1
    t = t.replace(stats_old, '文档统计：@@L@@ 行 / @@B@@ B。')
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


if __name__ == '__main__':
    main()
