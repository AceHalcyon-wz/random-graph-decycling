# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1876-A（$(0,1,2)$ 族的零集：弦避开终端邻域时 $\Phi\equiv0$；`PROVED`（$i\ge3$）$+$ 精确残余）**：设 $H=P_n$、$(u,v,w)=(0,1,2)$、$S=1+t$、$g=(i,j)$。**定理**：若 $i\ge3$（即弦与终端邻域 $\{0,1,2\}$ 不相交），则 $\Phi\equiv0$。
**证明**：两端点均 $\ge3$，故 $e_1=(0,1)$、$e_2=(1,2)$ 在 $H$ 与 $H/g$ 中都是原边，且 $0$ 的度恒为 $1$、$1$ 的邻域恒为 $\{0,2\}$——于是**型完全由 $(e_1\in F,\ e_2\in F)$ 决定**（$u\sim v\iff e_1$、$v\sim w\iff e_2$、$u\sim w\iff e_1\wedge e_2$，从而 $E\equiv0$）。故两张图的五型计数都**因子化**为「$(e_1,e_2)$ 的选择 $\times$ 其余边的森林多项式」：对 $H$ 得
$$A_H=S^{n-3},\quad B_H=tS^{n-3},\quad B'_H=tS^{n-3},\quad E_H=0,\quad D_H=t^2S^{n-3},\quad Z_H=S^{n-1};$$
对 $H/g$（记其余边的森林多项式为 $Z'$）得 $a=Z',\ b=tZ',\ b'=tZ',\ e=0,\ d=t^2Z'$。代入五项形
$$\Phi=eZ_H+Xb'+Yb-W(e+a)-A_Hd=tS^{n-3}\cdot tZ'+tS^{n-3}\cdot tZ'-t^2S^{n-3}Z'-S^{n-3}\cdot t^2Z'=0 .\qquad\square$$
**门**：$n=6..11$、$3\le i<j\le n-1$ 共 $83$ 个 $(n,i,j)$：$H$ 的因子化 $83/83$、$H/g$ 的比例关系 $a:b:b':d=1:t:t:t^2$ 与 $e=0$ 均 $83/83$、$\Phi=0$ 全成立。
**残余（$i=1,2$）与一次失败的自查**：$i\le2$ 时圈**穿过** $v$ 或 $w$，型不再由 $(e_1,e_2)$ 决定（$w=2$ 落在长弧上，$u\sim w$ 只需长弧的一条边）；本轮初稿曾把 $i=0$ 也按同一因子化计数，得 $\Phi=-t^2(1+t)^5$，与实测 $+t(1+t)^5$ 差一个 $-t$ 因子，据此定位到上述错误并**放弃**该论证；$i\in\{1,2\}$ 的 $\Phi=0$ 仍只有 R1875-A 的门（$165/165$），**未证**。
**结构读法**：本定理说明 **$\Phi$ 只测量「弦对终端邻域的扰动」**——弦的圈若不碰终端邻域，$(BL)$ 自动取等。这给一般 $(BL)$ 一个明确的形式：把 $H$ 按「终端邻域 vs 其余」分层，$\Phi$ 的全部质量应由**碰终端邻域的圈的森林多项式**贡献。此读法与 R1874-A（弦从 $u$ 出发、圈必经 $u$ ⟹ 非平凡且为平方）、R1875-A（弦在远处 ⟹ 恒零）完全一致。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1876.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1876 本轮差分**：%d 行 / %d B（相对 R1875 后基线 3282 行 / 704591 B）；增量 $=$ §9.8 的 R1876-A（$(0,1,2)$ 族 $i\ge3$ 的 $\Phi\equiv0$ `PROVED` $+$ 残余刻画 $+$ 一次失败自查）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1876-A)** $(0,1,2)$ 族、弦 $(i,j)$ 且 $i\ge3$ 时 $\Phi\equiv0$（`PROVED`：两图五型计数都因子化为「$(e_1,e_2)$ 选择 $\times$ 其余森林」，四项相乘相消；门 $83/83$）。**结构读法**：$\Phi$ 只测「弦对终端邻域的扰动」；$i\in\{1,2\}$ 未证。""")
if 'R1876-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1876（$(0,1,2)$ 族 $i\ge3$ 的零定理）**：两图因子化 $+$ 相消；门 $83/83$。"""
if 'R1876（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1876-A**：$(0,1,2)$ 族、弦 $(i,j)$ 且 $i\ge3$ 时 $\Phi\equiv0$ **`PROVED`**（两图计数均因子化为 $(e_1,e_2)$ 选择 $\times$ 其余森林：$A_H=S^{n-3}$、$B_H=B\'_H=tS^{n-3}$、$D_H=t^2S^{n-3}$；$a=Z\'$、$b=b\'=tZ\'$、$d=t^2Z\'$；四项相消），门 $83/83$。$i\in\{1,2\}$ 未证；初稿误把 $i=0$ 同法处理得 $-t^2(1+t)^5$ vs 真值 $+t(1+t)^5$，已定位并放弃。\n')
if 'R1876-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
