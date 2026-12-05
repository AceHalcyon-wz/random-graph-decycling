# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1887-A（圈族 $E_k$ 的勘误与扩表 $k\le7$；`COMPUTATIONAL`）**：R1886-A 的 $E_k$ 表中 **$E_4$ 写错**（漏了 $(2t^2+2t+1)$ 因子），本轮扩到 $k\le7$ 并给出**正确表**（$C_n$、终端 $(0,1,2)$、弦 $(0,3)$，$k=n-3$，已用 $\Phi=t(1+t)(1+2t)E_k$ 精确除尽核对）：
$$E_1=1;\quad E_2=2t^2+2t+1;\quad E_3=(t^2+t+1)(3t^2+3t+1);$$
$$E_4=(2t^2+2t+1)(2t^4+4t^3+6t^2+4t+1);\quad E_5=(t^4+2t^3+4t^2+3t+1)(5t^4+10t^3+10t^2+5t+1);$$
$$E_6=(t^2+t+1)(2t^2+2t+1)(3t^2+3t+1)(t^4+2t^3+5t^2+4t+1);\quad E_7=(t^6+3t^5+9t^4+13t^3+11t^2+5t+1)\cdot Z(C_7).$$
**结构发现（本轮唯一正面结果）**：$E_k$ **总含 $Z(C_k)$ 的「分圆部分」**：$k$ 奇时 $E_k=Z(C_k)\cdot R_k$（$Z(C_3)=3t^2+3t+1$、$Z(C_5)=1+5t+10t^2+10t^3+5t^4$、$Z(C_7)=\sum_{i\le6}\binom{7}{i}t^i$ 均显式出现）；$k$ 偶时 $E_k=\big(Z(C_k)/(1+2t)\big)\cdot R_k$（$k=2$：$2t^2+2t+1$；$k=6$：$(t^2+t+1)(2t^2+2t+1)(3t^2+3t+1)$）。**修正 R1886-A 的「even-law」猜测**：$E_k=(1+t)^k+t^k$ **只对 $k=2$ 成立**，$k=4,6$ 均**否**（$E_4$ 有 $5$ 个因子中的 $2$ 个、$E_6$ 有 $4$ 个），故该猜测**撤回**。
**残余 $R_k$ 无明显规律**（$R_4=2t^4+4t^3+6t^2+4t+1$、$R_5=t^4+2t^3+4t^2+3t+1$、$R_6=t^4+2t^3+5t^2+4t+1$、$R_7=t^6+3t^5+9t^4+13t^3+11t^2+5t+1$），故圈族的**完全闭式仍未获得**——只确定了「前导因子 $t^{j-2}(1+t)^{j-2}(1+2t)$ $+$ $Z(C_{n-j})$ 的分圆部分」两块。
**门**：$n=5..10$ 的 $6$ 组全部被 $t(1+t)(1+2t)$ 精确除尽，$E_k$ 表如上。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1887.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1887 本轮差分**：%d 行 / %d B（相对 R1886 后基线 3389 行 / 727576 B）；增量 $=$ §9.8 的 R1887-A（$E_k$ 勘误 $+$ 扩表 $k\le7$ $+$ $Z(C_k)$ 分圆部分结构 $+$ 撤回 even-law 猜测）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1887-A)** 圈族 $E_k$ **勘误**（R1886-A 的 $E_4$ 漏因子）：正确表 $E_2=2t^2+2t+1$、$E_3=(t^2+t+1)Z(C_3)$、$E_4=(2t^2+2t+1)(2t^4+4t^3+6t^2+4t+1)$、$E_5=(t^4+2t^3+4t^2+3t+1)Z(C_5)$、$E_6=(t^2+t+1)(2t^2+2t+1)(3t^2+3t+1)(t^4+2t^3+5t^2+4t+1)$、$E_7=(\cdots)Z(C_7)$；**$E_k$ 总含 $Z(C_k)$ 的分圆部分**（$k$ 奇取全、$k$ 偶除以 $(1+2t)$）；「even-law」猜测**撤回**。""")
if 'R1887-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1887（$E_k$ 勘误与扩表）**：$k\le7$ 正确表；$E_k$ 含 $Z(C_k)$ 分圆部分；even-law 撤回。"""
if 'R1887（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1887-A**：圈族 $E_k$ **勘误**（R1886-A 的 $E_4$ 漏 $(2t^2+2t+1)$）$+$ 扩表 $k\le7$：$E_2=2t^2+2t+1$、$E_3=(t^2+t+1)Z(C_3)$、$E_4=(2t^2+2t+1)(2t^4+4t^3+6t^2+4t+1)$、$E_5=(\cdots)Z(C_5)$、$E_6=(t^2+t+1)(2t^2+2t+1)(3t^2+3t+1)(\cdots)$、$E_7=(\cdots)Z(C_7)$ ⟹ **$E_k$ 总含 $Z(C_k)$ 的分圆部分**；「even-law」$(1+t)^k+t^k$ **仅 $k=2$ 成立，撤回**。\n')
if 'R1887-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
