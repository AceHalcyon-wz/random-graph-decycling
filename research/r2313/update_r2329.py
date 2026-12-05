# -*- coding: utf-8 -*-
"""Append R2329-A (bilinear D-C recursion for C_h), update 0.0, queue, 11.6."""
import io, os, shutil, re

ROOT = r'D:/Users/15272/Desktop/AI4MATH'
DOC = os.path.join(ROOT, '随机图去环数.md')
s = io.open(DOC, encoding='utf-8', newline='').read()
orig_lines = s.count('\n'); orig_bytes = len(s.encode('utf-8'))

BLOCK = r'''**R2329-A（非终端交叉项 $C_h$ 的双线性删除--收缩递推；PROVED-恒等式加门）**：探针头：$\mathcal G=C_h\succeq_{\rm coeff}0$（取自 §0.0 的唯一缺口，$h$ 两端均非终端），对象 = 极化型 $B(v_0,v_1)$，量词 = 每图每对非终端边，定义域 = 简单图或多重图（标号互异），状态 `COMPUTATIONALLY_VERIFIED`；$\mathcal P_1$ = 混合项 $D$ 的正性，$\mathcal P_2$ = 单非终端边基例。
**R2329-A(i)（递推；PROVED-恒等式）**：设 $h\ne g$ 均为非终端--非终端边，$v_0(H),v_1(H)$ 为 $T_{\rm c}(H)=Q(v_0+t v_1)$ 的两支。对 $g$ 作线性删除--收缩 $v_i(H)=v_i(H-g)+t\,v_i(H/g)$（$i=0,1$），由 $B$ 的双线性得
$$C_h(H)=C_h(H-g)+t^2C_h(H/g)+t\,D_{h,g},\qquad D_{h,g}=B(v_0(H-g),v_1(H/g))+B(v_0(H/g),v_1(H-g)).$$
**R2329-A(ii)（门）**：随机取两非终端边 $h,g$（$n_v\le8$、$m\le n_v+5$），$D_{h,g}\succeq_{\rm coeff}0$ 在 $65$ 组零负例（另 $35$ 组早测零负例）；脚本 `research/r2313/C_dc.py`、`C_dc2.py`。故若 $D\succeq0$ 普遍成立，$C_h$ 可按边数归纳：只要还有第二条非终端边就用递推，否则归入单边基例。
**R2329-A(iii)（单非终端边基例）**：当 $H$ 只有一条非终端--非终端边 $h$ 时，$H-h$ 与 $H/h$ 均为基类，故 R2328-A 的基类定理给出 $T_{\rm c}(H-h)\succeq0$、$T_{\rm c}(H/h)\succeq0$；此时 $C_h=(T_{\rm c}(H)-T_0-t^2T_1)/t$，只需证 $T_{\rm c}(H)\succeq T_0+t^2T_1$。该图可写成「基类连接子 + 一条非终端边」的有限因子模型，留作显式代数证书。
**R2329-A(iv)（状态）**：$C_h$ 仍未证；本轮把它压成两个显式子缺口：混合项 $D\succeq0$ 与单边基例。两者均不改变 `CONDITIONAL` 状态，也不得把门读作证明。
(Δ行 +AAA, ΔB +BBB)
'''
assert '|' not in BLOCK
for ch in ('\x0b', '\x0c', '\r', '\t'):
    assert ch not in BLOCK, repr(ch)
for ln in BLOCK.split('\n'):
    assert ln.count('$') % 2 == 0, ('odd dollars', ln[:80])

ANCHOR = '### 2.2 $(L)$ 的七个等价投影（同一标量）'
assert s.count(ANCHOR) == 1
s = s.replace(ANCHOR, BLOCK + '\n' + ANCHOR, 1)

lines = s.split('\n')
i0 = next(i for i, l in enumerate(lines) if l.startswith('最新 R = R2328-A'))
assert lines[i0 + 2].startswith('结论：') and lines[i0 + 4].startswith('下一步（唯一）：①')
NEW00 = [
    '最新 R = R2329-A：**$C_h$ 的双线性删除--收缩递推 $C_h(H)=C_h(H-g)+t^2C_h(H/g)+tD_{h,g}$（PROVED-恒等式）**，混合项 $D\\succeq0$ 在 $65$ 组随机边上零负例；若 $D\\succeq0$ 与单非终端边基例成立，则 $C_h\\succeq0$ 由边数归纳闭合。$\\mathcal K$ 仍为 `CONDITIONAL`；P1a 未达成；$(U)$ 未动。',
    '',
    '结论：非终端交叉项被压成两个显式子缺口（$D$ 的正性与单边基例）；基类定理（R2328-A）已无条件，$\\mathcal K$ 无一般证明。',
    '',
    '下一步（唯一）：① 证 $D\\succeq0$ 与单非终端边基例（两轮内）；② 若①两轮无纸面推进，回 $\\partial\'$ 与紧化边界；③ 低优先：$(U)$ 的 F24 余项定号、Cao 条件化 $\\theta$、$\\bar\\pi$ 与 $\\mathcal D$。',
]
for l in NEW00: assert l.count('$') % 2 == 0, l[:60]
lines[i0:i0 + 5] = NEW00
s = '\n'.join(lines)

lines = s.split('\n')
j = next(i for i, l in enumerate(lines) if l.startswith('当前队首（2026-11-06，R2328-A 后）'))
NEWQ = ('当前队首（2026-11-06，R2329-A 后）：① 证混合项 $D_{h,g}\\succeq_{\\rm coeff}0$ 与单非终端边基例（$T_{\\rm c}(H)\\succeq T_0+t^2T_1$；'
        '两轮内）；② 若①两轮无纸面推进，回 $\\partial\'$ 与紧化边界；③ 低优先：$(U)$ 的 F24 余项定号、Cao 条件化 $\\theta$、$\\bar\\pi$ 与 $\\mathcal D$。'
        '两项两轮无实质推进则回到 $(L)$ 的层熵律。历史分层路线保留如下，不再作为主攻。')
assert NEWQ.count('$') % 2 == 0
lines[j] = NEWQ
s = '\n'.join(lines)

lines = s.split('\n')
k = next(i for i, l in enumerate(lines) if l.startswith('R2328 弧审稿结论'))
REV = ('R2329 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：$C_h$ 的双线性删除--收缩递推把非终端交叉项压成混合项 $D$ 与单边基例两个显式缺口，'
       '并给 $D$ 的 $65$ 组零负例门；属瓶颈刻画级增量，仍不含 P1a 定理。硬伤：① $D$ 只有有限门，无证明；'
       '② 单边基例只给出「应为有限因子模型」的路线，未写证书；③ 递推要求存在第二条非终端边，单边情形须独立处理，不能读作归纳自动闭合；'
       '④ 不得因门零负例把 $C_h$ 写成已证；⑤ 下一轮须直接处理 $D$ 或单边基例，否则按队列回 $\\partial\'$。')
assert REV.count('$') % 2 == 0
lines.insert(k + 1, REV)
s = '\n'.join(lines)

for _ in range(8):
    nl, nb = s.count('\n'), len(s.encode('utf-8'))
    pair = '(Δ行 %+d, ΔB %+d)' % (nl - orig_lines, nb - orig_bytes)
    if '(Δ行 +AAA, ΔB +BBB)' in s:
        s = s.replace('(Δ行 +AAA, ΔB +BBB)', pair, 1)
    else:
        s2 = re.sub(r'\(Δ行 [+-]\d+, ΔB [+-]\d+\)', pair, s, count=1)
        if s2 == s: break
        s = s2
    nl2, nb2 = s.count('\n'), len(s.encode('utf-8'))
    if '(Δ行 +AAA' not in s and (nl2 - orig_lines, nb2 - orig_bytes) == (nl - orig_lines, nb - orig_bytes):
        break
assert '(Δ行 +AAA' not in s

bak = os.path.join(ROOT, 'logs', 'backups', '随机图去环数.md.r2329.bak')
os.makedirs(os.path.dirname(bak), exist_ok=True)
shutil.copy2(DOC, bak)
tmp = DOC + '.tmp'
with io.open(tmp, 'w', encoding='utf-8', newline='\n') as f:
    f.write(s)
os.replace(tmp, DOC)
print('backup', bak)
print('orig', (orig_lines, orig_bytes), 'new', (s.count('\n'), len(s.encode('utf-8'))),
      'delta', (s.count('\n') - orig_lines, len(s.encode('utf-8')) - orig_bytes))
