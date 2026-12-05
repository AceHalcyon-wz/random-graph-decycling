import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2059.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2059-A（边消去恒等式扩到"臂型"边；$\partial_{t_v}\Phi=2t_vT(H_0/\mathrm{arm})+\mathrm{CROSS}_0(H_0,\mathrm{arm})$ ⟹ 两纸面口合一）.**
(i) 恒等式扩域（`PROVED`+门）：R2040-A 的 $T(H)=T(H-e)+t_e^2T(H/e)+t_e\,\mathrm{CROSS}_0(H,e)$ 对**只与三点之一相接**的边 $e$ 亦成立（收缩只把该点与一个外部点合并，$\{u,v,w\}$ 仍互异、分拆良定义）。门：$uvw{+}uw$、$2uvw$、$uvw$ 三实例各取一条 $v$-臂，逐项相等。
(ii) 导数恒等式（`PROVED`）：对二次式取 $\partial_{t_e}$ 得 $\partial_{t_e}T=2t_eT(H/e)+\mathrm{CROSS}_0(H,e)$；又 $\Phi=T\vert_{\text{翼权}=0}$（R2044-A），故
$$\frac{\partial\Phi}{\partial t_v}=2t_v\,T(H_0/\mathrm{arm})+\mathrm{CROSS}_0(H_0,\mathrm{arm}),\qquad H_0=H\setminus(\text{翼叶}).$$
(iii) 推论（归约闭环）：于是 $\partial_{t_v}\Phi\succeq0$ 由"$T(H_0/\mathrm{arm})\succeq0$（主靶在收缩图上）"与"$\mathrm{CROSS}_0(H_0,\mathrm{arm})\succeq0$（XB 臂型情形）"推出，从而
$$T\succeq0\ (\text{基类})\ \Longleftarrow\ \big[uw\text{-叶族（已证）}\big]+\big[T\succeq0\ \text{于收缩图}\big]+\big[\text{XB 含臂型边}\big].$$
(iv) 合并：混合 $uvw$ 的 $\Phi\succeq0$ 不再是与 XB 并列的独立纸面口，而**并入 XB**（臂型情形）；当前唯一纸面口为"XB（一切不把三点中两点合并的边）"。
状态：(i)(ii) 恒等式（含门）；(iii) 条件归约；(iv) 合并；MTP 仍 `CONJECTURAL`，主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert '@@' not in blk and '|' not in blk
    lines = t.split('\n')
    assert lines[6].startswith('最新 R = R2058-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2058-A', '最新 R = R2059-A')
    ins_old = '与其极化恒等式读法（R2058-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '边消去扩到臂型边、$\\partial_{t_v}\\Phi=2t_vT(H_0/{\\rm arm})+\\mathrm{CROSS}_0$ ⟹ 两纸面口合一（R2059-A）；')
    stats_old = '文档统计：3178 行 / 749576 B。'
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
    assert '\r' not in t
    io.open(DOC, 'w', encoding='utf-8', newline='\n').write(t)
    print('WRITTEN %d -> %d (+%d), %d -> %d (+%d)' % (old_lines, L, L - old_lines, old_bytes, B, B - old_bytes))
    print('checks', t.count('@@'), t.count('|'), t.count('$$') % 2, t.count('R2059-A'))


if __name__ == '__main__':
    main()
