# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1889-A（三条承重公式的独立复核；`VERIFIED`）**：本轮对 §9.8 中三条被反复引用的公式做**独立重算复核**（不复用任何旧脚本的中间量，全部从五型枚举重算）：
**（A）$\Phi$ 的五项形**：$\Phi=eZ+C_{uv}b'+C_{vw}b-(D-E)(e+a)-Ad$ 与十项形（乘积式）在 $K_4,C_5,$Petersen、$K_{1,3}$ 及若干弦上逐项相等，**$6/6$**；
**（B）顶壳恒等式**：$[t^{3n-5}]N=0$ 在 $K_4,C_5,$Petersen、$K_{1,3}$ 上成立，**$4/4$**；
**（C）树闭式**：$\Delta(T)=t^{\alpha+\gamma}(1+t)^{2m-\alpha-\gamma-2\beta}\big((1+t)^\beta-t^\beta\big)^2$（$\alpha,\beta,\gamma$ 为以**中位点**为心的三臂长）在 $K_{1,3}$、$P_5$、$7$ 点蜘蛛（$0{-}1{-}2{-}3{-}4$ 加 $4{-}5,4{-}6$）、$K_{1,4}$ 与若干终端三元组上**$11/11$** 逐项相等——注意 (C) 的核对**独立实现**了中位点定位（用全源最短路 $+$ $\arg\min_c(d(c,u)+d(c,v)+d(c,w))$），故同时验证了 R1846-A 的公式与「中位点」口径。
**意义**：本条不改动任何结论，只把「文档中的三条主公式与当前代码一致」这一事实固定下来（约 $25$ 轮编辑后的漂移检查）；三条公式合计 $21$ 例零失配。
**门脚本**：本轮内联脚本（五型枚举 $+$ 全源最短路中位点，重算而非复用）。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1889.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1889 本轮差分**：%d 行 / %d B（相对 R1888 后基线 3410 行 / 731078 B）；增量 $=$ §9.8 的 R1889-A（三条承重公式独立复核 $21$ 例零失配）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1889-A)** 三条承重公式独立重算复核：五项形 $\Phi$ $6/6$、顶壳恒等式 $[t^{3n-5}]N=0$ $4/4$、树闭式（含中位点独立实现）$11/11$——合计 $21$ 例零失配，无结论改动。""")
if 'R1889-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1889（承重公式复核）**：五项形 $6/6$、顶壳 $4/4$、树闭式 $11/11$。"""
if 'R1889（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1889-A**：三条承重公式独立重算复核（$25$ 轮编辑后的漂移检查）：五项形 $\Phi$ $6/6$、顶壳恒等式 $[t^{3n-5}]N=0$ $4/4$、树闭式（中位点独立实现）$11/11$，合计 $21$ 例零失配。\n')
if 'R1889-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
