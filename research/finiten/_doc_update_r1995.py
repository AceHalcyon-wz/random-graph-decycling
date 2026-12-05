import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r1995.md'
ANCHOR6 = '## 6 严格下界机器'
ANCHOR12 = '## 12 当前状态、依赖地图与下一步'

RBLOCK = r'''**R1995-A（无标记 2-和延拓定理：$\Phi$ 的三项括号分解与 $(BL)$ 的 2-和传递性）.**
设 $G=G_1\cup_{s,t}G_2$ 是 2-和，三标记边 $e,f,g$ 全在 $G_1$ 内。记 $r=R^{st}_{G_2}$、$w=Z_{G_2}-R^{st}_{G_2}$（$w\succeq0$ 逐系数：它是“$s,t$ 不连通”的森林和），并对 $G_1$ 定义三个括号
$$A={\rm Br}(z,z),\quad B={\rm Br}(z,r)+{\rm Br}(r,z),\quad C={\rm Br}(r,r),$$
其中 ${\rm Br}(u,v)=\sum_{S\in\{\{e\},\{f\},\{g\},\emptyset\}}\varepsilon_S\,u_{S}v_{S^c}$（$\varepsilon=+1,+1,-1,-1$），$u_S$ 取 $Z_{1,S}$ 或 $R^{st}_{G_1/S}$。则
$$\Phi_G=w^2A+rw\,(2A-B)+r^2(A-B+C).$$
证明：把 $z=w+r$ 代入 $z^2A-zrB+r^2C$ 即得。故若 $A\succeq0$、$2A-B\succeq0$、$A-B+C\succeq0$，则 $\Phi_G\succeq0$——**$(BL)$ 在无标记 2-和延拓下保持**。
门：随机 $G_1$（$(BL)$ 定义域）配 $G_2=P_1$、$P_3$ 与随机图的 $540$ 例恒等式逐位精确；三系数各 $540/540$ 系数级非负。独立大样本：$A$ $13841/13841$、$2A-B$ $269/269$、$A-B+C$ $276/276$ 零违例；R1993-A 的无证明门 $135/135$ 由此获得结构解释。
读法：$A=\Phi_{G_1}$（即 $(BL)$ 本身），$2A-B={\rm Br}(z,w)+{\rm Br}(w,z)$，$A-B+C={\rm Br}(w,w)$——三条是同一括号族在权重 $z,w$ 上的取值；等价地 $U(\lambda)={\rm Br}(z+\lambda w,z+\lambda w)=A+\lambda(2A-B)+\lambda^2(A-B+C)$ 的系数全非负。
遗留：(i) $2A-B$ 与 $A-B+C$ 的一般证明；(ii) $(ef;g)$ 分裂（$e,f\in G_1$、$g\in G_2$）仍只有三项形（R1992-A），传递性未定；(iii) $(e;fg)$ 分裂由 $D_1D_2$ 给出（R1992-A），$D_2$ 仍为门。
状态：恒等式与条件定理 `PROVED`；三条括号不等式 `CONJECTURAL`（门）；主靶不变。(@@DL@@ 行，@@DB@@ B)

'''

REVIEW = r'''**R1995 对抗审查（无标记 2-和延拓的三项分解）.**

档次：把“无标记 2-和延拓”从无证明的经验门（R1993-A 的 $135/135$）变成条件定理：延拓后的 $\Phi$ 是三个显式括号系数在 $(w,r)$ 中的二次型，$(BL)$ 的保持性归结为 $2A-B\succeq0$ 与 $A-B+C\succeq0$ 两条同族多项式不等式。这是 2-和归纳机器的最后一块结构：$(BL)$ 的传递性只差这两条与分裂情形的 $D_2$。属结构定理级净增。
硬伤：① 两条新不等式无证明，且定义域未定（$(BL)$ 域外可能失败）；② 恒等式本身平凡（$z=w+r$ 展开），价值全在分解选择；若两系数不能证，只是把缺口换了位置；③ $(ef;g)$ 分裂的三项形没有类似的非负分解候选；④ 门全是 $n\le7$ 随机图，稠密/大围长对抗薄弱；⑤ $w=Z-R$ 的“不连通”读数直观，但无已知正性理论支撑。
升档路径：① 把 $U(\lambda)={\rm Br}(z+\lambda w,z+\lambda w)$ 的 $\lambda$-族与 R1725-D 的 $\partial_ep\ge0$ 对接（$w$ 是“不连通”部分，$\lambda$ 对应虚/负权重）；② 先证 $A-B+C\succeq0$（$w$-括号，最纯、不含混合项）；③ 用 2-和递归把 $2A-B\succeq0$ 化为同一族在更小图上的实例，形成良基归纳。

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
    assert lines[6].startswith('最新 R = R1994-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    assert t.count(ANCHOR12) == 1
    t = t.replace(ANCHOR12, REVIEW + ANCHOR12)
    frontier = old_frontier.replace('最新 R = R1994-A', '最新 R = R1995-A')
    ins_old = '$815/815$ 恒零；R1994-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '无标记 2-和延拓定理 $\\Phi_G=w^2A+rw(2A-B)+r^2(A-B+C)$（$540/540$；三系数各 $540/540$，大样本 $13841$/$269$/$276$ 零违例；R1995-A）；')
    stats_old = '文档统计：2499 行 / 633273 B。'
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
    print('counts R1995-A', t.count('R1995-A'))

if __name__ == '__main__':
    main()
