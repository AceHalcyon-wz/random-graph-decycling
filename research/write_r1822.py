# -*- coding: utf-8 -*-
"""Insert R1822-A/B into 随机图去环数.md and refresh AGENT/README/diff."""
import io, os, shutil, time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md')
AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md')
BAK = os.path.join(ROOT, 'logs', 'backups')
os.makedirs(BAK, exist_ok=True)

s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1

block = r'''**R1822-A（$(H_2)$ 的互补型：四正两负、负部为 $A\cdot D$；`PROVED`-代数 $+$ 门 $84/84$）**：在 R1779-A 的五型记法下把七个乘积项按「公共型」重组（用 $Z=A+B+B'+E+D$、$Z_h=A_h+B_h+B'_h+E_h+D_h$）：
$$(H_2)=E_h\,(Z-D)+E\,(Z_h-D_h)+B\,B'_h+B_h\,B'-A\,D_h-A_h\,D .$$
**证明**：$AE_h+BE_h+B'E_h+EE_h=E_h(Z-D)$、$A_hE+B_hE+B'_hE+E_hE=E(Z_h-D_h)$，相加即 R1779-A。**读法**：正部四项**全部**是型计数之积（$Z-D\succeq0$、$Z_h-D_h\succeq0$ 因 $D$ 是单型），负部**只剩** $A D_h$ 与 $A_h D$——即「全分离 $\times$ 全连通」的两个极端型配对，$E\cdot E_h$ 不再出现在负部。**门**：对直接 $(H_2)$ 逐项核验 $84/84$（随机简单图 $n\le7$、干净 $g$）。脚本 `research/r1822_complement_form.py`，落盘 `decycling_results/finiten/r1822_complement_form.json`。

**R1822-B（一侧恒成立、另一侧不成立；D-295）**：把 R1822-A 按「$h$ 出现在哪一侧」两分：
$$X=E_h(Z-D)+B B'_h-A D_h,\qquad Y=E(Z_h-D_h)+B_hB'-A_hD,\qquad (H_2)=X+Y .$$
实测（同上 $84$ 例）：$Y\succeq0$ **$84/84$**；$X\succeq0$ **$80/84$**（$4$ 例含负）。更细的逐项拆：$A D_h\preceq E_h(Z-D)$ $73/84$、$A_hD\preceq E(Z_h-D_h)$ $82/84$——**故 D-295**：「$A\cdot D$ 被同侧 $E\cdot(Z-D)$ 吸收」不成立，$B B'$ 交叉项必须参与（$Y$ 的 $2$ 例亏损由 $B_hB'$ 补上）。**新靶**：$Y\succeq0$ 是一条比 GAP-95 严格更弱的**单侧**不等式（只含 $Z_h-D_h$、$A_h$、$B_h$ 与 $E,B',D$），若成立则 $(H_2)\succeq X+Y$ 仍需 $X$ 的 $4$ 例亏损被 $Y$ 的余量吸收——这给出「$X$ 的亏损集 $=$ $g$ 接终端/近终端」的可判形态。脚本同上。

'''
s = s.replace(anchor, block + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1822.md' % stamp))
io.open(DOC, 'w', encoding='utf-8').write(s)

# diff line
diff = ('\n\n**R1822 本轮差分**：$%d$ 行 / $%d$ B（相对 R1817 后基线 $2856$ 行 / $%d$ B）；'
        '增量 $=$ §9.8 的 R1822-A/B $+$ D-295；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8')), 610602))
assert 'R1822 本轮差分' not in s
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8').write(s)

# AGENT status
a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r'**(R1822-A/B)** $(H_2)$ 的**互补型** $(H_2)=E_h(Z-D)+E(Z_h-D_h)+BB\'_h+B_hB\'-AD_h-A_hD$（`PROVED`-代数，门 $84/84$）：'
       r'正部四项全为型计数之积，负部只剩「全分离 $\times$ 全连通」$AD_h+A_hD$；'
       r'按 $h$ 所在侧两分 $(H_2)=X+Y$：$Y\succeq0$ $84/84$、$X\succeq0$ $80/84$；逐项拆死（D-295：$AD_h\preceq E_h(Z-D)$ 仅 $73/84$、$A_hD\preceq E(Z_h-D_h)$ 仅 $82/84$）。')
if 'R1822-A/B' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8').write('\n'.join(lines))

# README index
r = io.open(RM, encoding='utf-8').read()
ent = (r'\n\n**R1822（$(H_2)$ 的互补型与单侧判决）**：`r1822_complement_form.py`（恒等式 $84/84$；'
       r'$Y\succeq0$ $84/84$、$X\succeq0$ $80/84$、逐项 $73/84$ 与 $82/84$；落盘 `finiten/r1822_complement_form.json`）。')
if 'r1822_complement_form' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8').write(r)

print('done; doc lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')))
