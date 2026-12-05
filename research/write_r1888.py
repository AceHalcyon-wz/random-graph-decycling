# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1888-A（「近弧因子律」只在终端 $(0,1,2)$ 上成立；`COMPUTATIONAL` no-go）**：R1886-A/R1887-A 的圈族闭式
$$\Phi\big(C_n;(0,j)\big)=t^{\,j-2}(1+t)^{\,j-2}(1+2t)\,E_{n-j}$$
是在**终端为三个连续顶点** $(0,1,2)$ 时得到的。自然的问题是：它是否只依赖「弦的位置 $(0,j)$」而与终端位置无关？**答：否**。取同样的 $C_6$、同样的弦 $(0,2)$，把终端换成 $(0,1,5)$（即 $u,v$ 相邻、$w$ 在对侧）：
$$\Phi=t\big(32t^6+97t^5+139t^4+115t^3+57t^2+16t+2\big),$$
其中 $6$ 次因子在 $\mathbb Q$ 上**不可约**（sympy `factor` 原样输出），故 $\Phi$ **不含** $(1+t)$、$(1+2t)$ 任何因子——「近弧因子律」在此**完全失效**（$j-2=0$ 时该律本应给因子 $(1+2t)$）。
**结论（no-go）**：近弧/远弧分解**依赖终端配置**，不是弦位置的函数；这与 R1862-A 的不对称性（$\Delta$ 只有 $u\leftrightarrow w$ 对称、非三终端全对称）同一根源：$u,v,w$ 的相对位置决定「弦把环分成几段、每段是否被终端分割」。
**边界**：$(0,1,2)$ 族之所以有该律，是因为三终端连续、近弧 $0\to j$ 上恰有 $j-1$ 个非终端顶点、远弧 $j\to 0$ 上有 $n-j-1$ 个，两段的 $Z$-因子各自独立；$(0,1,n-1)$ 族中 $w$ 落在远弧上，远弧被 $w$ 切成两段，故分解不再按 $j$ 的二分段。
**门**：$C_6$ 两种终端配置的同弦值（见 R1886 打印表与本轮 $\Phi$ 的全多项式）；不可约性由 sympy `factor` 给出。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1888.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1888 本轮差分**：%d 行 / %d B（相对 R1887 后基线 3399 行 / 729354 B）；增量 $=$ §9.8 的 R1888-A（近弧因子律依赖终端配置的 no-go）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1888-A)** 近弧因子律 $\Phi(C_n;(0,j))=t^{j-2}(1+t)^{j-2}(1+2t)E_{n-j}$ **只在终端 $(0,1,2)$ 成立**：换成 $(0,1,5)$ 后 $C_6$ 的弦 $(0,2)$ 给 $t(32t^6+97t^5+139t^4+115t^3+57t^2+16t+2)$（$6$ 次因子不可约、无 $(1+t)/(1+2t)$ 因子）。故分解依赖终端配置，与 R1862-A 的 $u\leftrightarrow w$ 不对称同源。""")
if 'R1888-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1888（近弧因子律的终端依赖）**：$(0,1,5)$ 终端下律失效（$C_6$、弦 $(0,2)$，不可约 $6$ 次因子）。"""
if 'R1888（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1888-A**：近弧因子律 $\Phi(C_n;(0,j))=t^{j-2}(1+t)^{j-2}(1+2t)E_{n-j}$ **只在终端 $(0,1,2)$ 成立**；$(0,1,5)$ 下 $C_6$ 弦 $(0,2)$ 给 $t(32t^6+97t^5+139t^4+115t^3+57t^2+16t+2)$（$6$ 次不可约、无 $(1+t)/(1+2t)$）⟹ 分解依赖终端配置，与 R1862-A 的 $u\leftrightarrow w$ 不对称同源。\n')
if 'R1888-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
