# -*- coding: utf-8 -*-
"""Append R2326-A, update 0.0, 10.5 queue, 11.6 review."""
import io, os, shutil, re

ROOT = r'D:/Users/15272/Desktop/AI4MATH'
DOC = os.path.join(ROOT, '随机图去环数.md')
s = io.open(DOC, encoding='utf-8', newline='').read()
orig_lines = s.count('\n'); orig_bytes = len(s.encode('utf-8'))

BLOCK = r'''**R2326-A（系列归约、爪核闭式与交叉项引理的收口判决；PROVED 加 `COMPUTATIONALLY_VERIFIED`）**：探针头：$\mathcal G=T_{\rm c}\succeq_{\rm coeff}0$（取自 §0.0 的 $\mathcal K$），对象 = $T_{\rm c}$ 与交叉项 $C_h$，量词 = 每图每标号，定义域 = 与 §0.0 同款，状态 `CONDITIONAL`（唯一条件仍为 $C_h\succeq0$）；$\mathcal P_1$ = 系列归约，$\mathcal P_2$ = 爪核正性。
**R2326-A(i)（系列归约；PROVED-恒等式）**：若 $x$ 为非终端二度点、邻点 $y,z$，$H_1=H-x$，$H_2=H-x+yz$，则每类 $X$ 满足 $X_H=(1+t)X_{H_1}+tX_{H_2}$（按 $x$ 的两条邻边取 $0,1,2$ 条分类；取两条时等同加边 $yz$）。故 $T_{\rm c}(H)=(1+t)^2T_{\rm c}(H_1)+t^2T_{\rm c}(H_2)+2t(1+t)B(v_1,v_2)$。门：$43$ 个随机含二度非终端图逐系数恒等式成立，且系列交叉项 $B\succeq_{\rm coeff}0$ 全部成立；脚本 `research/r2313/series_probe.py`。
**R2326-A(ii)（爪核闭式；PROVED，门 $k=1..4$）**：$k$ 个三邻域非终端顶点（每个与 $u,v,w$ 相连）且无其它边时
$$T_{\rm c}=k\,t^2(1+3t)^{2k-2}(1+2t+kt^2)\succeq_{\rm coeff}0.$$
这是 $T_{\rm c}$ 的新无穷族闭式；$k=1$ 退化为 $t^2(1+t)^2$。
**R2326-A(iii)（归约合成）**：叶子剥离与系列归约把图化到「非终端度 $\ge3$」；此时若无非终端--非终端边，图即爪核加终端束，由 (ii) 与 R2325-A(ii) 的连接子闭式处理；若有，则用 R2324-A(i) 的删除--收缩，唯一条件仍是 $C_h\succeq0$ 的两格支配。
**R2326-A(iv)（收口判决）**：$C_h\succeq0$ 的两轮已用尽（R2325-A 的 $\tau$ 与乘积否证加本轮系列路线），仍未给出纸面证明；按 §10.5 规则把 ① 降级为背景开缺口，队首改为 R2312-A(iv) 的 $\partial'$ 与紧化边界成对。$C_h$ 的广义门（$2\,347$ 条边与证书树）保持零负例，未见反例。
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
i0 = next(i for i, l in enumerate(lines) if l.startswith('最新 R = R2325-A'))
assert lines[i0 + 2].startswith('结论：') and lines[i0 + 4].startswith('下一步（唯一）：①')
NEW00 = [
    '最新 R = R2326-A：**系列归约 $X_H=(1+t)X_{H_1}+tX_{H_2}$（PROVED）** 与爪核闭式 $T_{\\rm c}=kt^2(1+3t)^{2k-2}(1+2t+kt^2)$（PROVED）；叶子剥离加系列归约把 $\\mathcal K$ 化到非终端度 $\\ge3$，若无非终端--非终端边即爪核加终端束。交叉项引理 $C_h\\succeq0$ 两轮用尽仍未证，降为背景开缺口。$\\mathcal K$ 仍为 `CONDITIONAL`；P1a 未达成；$(U)$ 未动。',
    '',
    '结论：$\\mathcal K$ 的剩余图类已压到非终端度 $\\ge3$，基类残余为爪核加终端束；$C_h$ 两格支配为背景缺口；$\\mathcal K$ 无一般证明。',
    '',
    '下一步（唯一）：① 回 R2312-A(iv) 的 $\\partial\'$ 与紧化边界成对（含 $T_{\\rm c}$ 侧的爪核--终端束接口）；② 背景：$C_h$ 的两格支配；③ 低优先：$(U)$ 的 F24 余项定号、Cao 条件化 $\\theta$、$\\bar\\pi$ 与 $\\mathcal D$。',
]
for l in NEW00: assert l.count('$') % 2 == 0, l[:60]
lines[i0:i0 + 5] = NEW00
s = '\n'.join(lines)

lines = s.split('\n')
j = next(i for i, l in enumerate(lines) if l.startswith('当前队首（2026-11-06，R2325-A 后）'))
NEWQ = ('当前队首（2026-11-06，R2326-A 后）：① 回 R2312-A(iv) 的 $\\partial\'$ 与紧化边界成对'
        '（含 $T_{\\rm c}$ 侧的爪核--终端束接口）；② 背景：交叉项引理 $C_h\\succeq_{\\rm coeff}0$ 的两格支配；'
        '③ 低优先：$(U)$ 的 F24 余项定号、Cao 条件化 $\\theta$、$\\bar\\pi$ 与 $\\mathcal D$。'
        '两项两轮无实质推进则回到 $(L)$ 的层熵律。历史分层路线保留如下，不再作为主攻。')
assert NEWQ.count('$') % 2 == 0
lines[j] = NEWQ
s = '\n'.join(lines)

lines = s.split('\n')
k = next(i for i, l in enumerate(lines) if l.startswith('R2325 弧审稿结论'))
REV = ('R2326 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：系列归约与爪核无穷族闭式是 $T_{\\rm c}$ 侧两条新的无条件结果，'
       '把 $\\mathcal K$ 的剩余图类压到非终极度 $\\ge3$；属结构定理级增量，仍不含 P1a 定理。硬伤：① 系列恒等式只在简单图 $43$ 例验证，'
       '多重图与终端二度点未测；② 系列交叉项 $B\\succeq0$ 只有有限门，不能写成已证；③ 爪核闭式只覆盖无终端束情形，'
       '带终端束的基类仍未闭合；④ $C_h$ 降级不等于否定，广义门零负例仍在；⑤ 下一轮起按队列转向 $\\partial\'$。')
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

bak = os.path.join(ROOT, 'logs', 'backups', '随机图去环数.md.r2326.bak')
os.makedirs(os.path.dirname(bak), exist_ok=True)
shutil.copy2(DOC, bak)
tmp = DOC + '.tmp'
with io.open(tmp, 'w', encoding='utf-8', newline='\n') as f:
    f.write(s)
os.replace(tmp, DOC)
print('backup', bak)
print('orig', (orig_lines, orig_bytes), 'new', (s.count('\n'), len(s.encode('utf-8'))),
      'delta', (s.count('\n') - orig_lines, len(s.encode('utf-8')) - orig_bytes))
