# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1866-A（$(BL)$ 的扩门与壳结构；`COMPUTATIONAL` $+$ 一条 no-go）**：把 $(BL)$ 的门从 $n\le8$ 扩到 $n\le9$（随机 $n\in\{4,\dots,9\}$、$m\le n+5$、随机终端三元组、随机增边，$331$ 个可用例）：$\Phi\succeq_{\rm coeff}0$ **$0/331$ 违例**；五项形 $\Phi=eZ(H)+C_{uv}(H)b'+C_{vw}(H)b-(D-E)(e+a)-Ad$ 在全部 $331$ 例上作为恒等式通过（脚本内 `assert`）。**壳结构**：$\deg\Phi$ 的直方图（$n\le9$）显示 $\deg\Phi\le 2n-5$：$n=9$ 的最大次数为 $13$、$n=8$ 为 $11$、$n=7$ 为 $9$——即**顶壳 $t^{2n-4}$ 及其以上恒为 $0$**；另有 $31/331$ 例 $\Phi\equiv0$（含 $C_5$ 的 $g=(1,3)$）。**no-go（本轮自查）**：初稿预测 $[t^{2n-4}]\Phi=\tau(H)\cdot\big([t^{n-3}]B(H/g)+[t^{n-3}]B'(H/g)\big)$，实测**假**（$79/331$ 命中，多数例该壳为 $0$）——原因是各因子的最高次不能同时取到（$H$ 为树时 $Z(H)$ 的最高次因子与 $e$ 的最高次因子互斥）。故 $(BL)$ 的最高非零壳是 $2n-5$，比 $N$ 的（$3n-6$）低一阶，与 $\Delta$ 的（$2n-4$）同阶但**再降一壳**——这与「$(BL)$ 是 $\Delta$ 的一阶极化」自洽。
**读法**：$(BL)$ 在 $n\le9$ 的全部随机例上成立且顶壳恒零，说明它不是「低阶现象」，而是与 $\Delta$ 同型的整多项式正性；其顶壳消失的**机制**（哪两项精确对消）**尚未确定**，是下一轮的自然首动作（对照 R1857-A：$N$ 的顶壳消失由 Schur 余的秩 2 结构给出）。
**门**：`r1866_bl_shell.py`（$331$ 例：$\Phi\succeq0$、五项形恒等式、$\deg\Phi$ 直方图、leading 公式否证）。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1866.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1866 本轮差分**：%d 行 / %d B（相对 R1865 后基线 3189 行 / 685402 B）；增量 $=$ §9.8 的 R1866-A（$(BL)$ 扩门 $331/331$、五项形恒等式、$\deg\Phi\le2n-5$、leading 公式否证）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1866-A)** $(BL)$ 扩门 $331/331$（$n\le9$）；五项形恒等式全通过；$\deg\Phi\le2n-5$（顶壳 $2n-4$ 恒零），$31/331$ 例 $\Phi\equiv0$；初稿的 leading 公式 $[t^{2n-4}]\Phi=\tau(H)(\cdot)$ **假**（$79/331$），已登记 no-go。""")
if 'R1866-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1866（$(BL)$ 扩门）**：`r1866_bl_shell.py`（$331$ 例 $\Phi\succeq0$；$\deg\Phi\le2n-5$；leading 公式否证）。"""
if 'R1866（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1866-A**：$(BL)$ 扩门 $331/331$（$n\le9$）；五项形恒等式通过；$\deg\Phi\le2n-5$（顶壳 $2n-4$ 恒零）、$31/331$ 例 $\Phi\equiv0$；leading 公式否证（$79/331$）。\n')
if 'R1866-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
