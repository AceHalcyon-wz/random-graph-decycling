# -*- coding: utf-8 -*-
"""Append R2327-A, update 0.0, 10.5 queue, 11.6 review."""
import io, os, shutil, re

ROOT = r'D:/Users/15272/Desktop/AI4MATH'
DOC = os.path.join(ROOT, '随机图去环数.md')
s = io.open(DOC, encoding='utf-8', newline='').read()
orig_lines = s.count('\n'); orig_bytes = len(s.encode('utf-8'))

BLOCK = r'''**R2327-A（$\partial'$ 的矩阵刻画与字面复形的否证；PROVED-恒等式加 no-go）**：探针头：$\mathcal G=$ R2312-A(iv) 的 $\partial'$ 与紧化边界配对（取自 §10.5 队首 ①），对象 = 五类二次型 $T_{\rm c}$ 的矩阵 $\Phi$、投影 $P$ 与秩一缺陷 $(E,L)$，量词 = 自由五计数环上恒等，定义域 = $\mathbb Z[t]$ 上的形式类向量，状态 `PROVED`-代数 / `GAP`-几何；$\mathcal P_1$ = 矩阵分解，$\mathcal P_2$ = 边界权重。
**R2327-A(i)（矩阵恒等式；PROVED，sympy 零残差）**：取 $z=(n,a,b,c,e)^\top$，$\Phi$ 的五行依次为 $(0,0,0,1,-1),(0,0,1,1,0),(0,1,0,1,0),(1,1,1,2,0),(-1,0,0,0,0)$，则 $T_{\rm c}=\frac12 z^\top\Phi z$。令 $Pz=(n,a,b,c+e,0)$，$E=(0,0,0,0,1)^\top$，$L=(2,1,1,2,1)^\top$，则 $P^2=P$、$z-Pz=z_e(0,0,0,-1,1)$、$L^\top E=1$，且
$$\Phi=P^\top\Phi P-(EL^\top+LE^\top),\qquad T_{\rm c}(z)=T_{\rm c}(Pz)-z_e\,L^\top z.$$
这把 R2312-A(ii) 的标量恒等式升为矩阵分解；缺陷恰是 $e$ 方向的秩一更新，边界权重为 $L^\top E=1$。
**R2327-A(ii)（字面复形的否证；no-go）**：若按 R2312-A(iv) 取三词复形 $0\to\mathbb Z[t]\mathbf e_e\xrightarrow{\partial}\mathbb Z[t]^3\xrightarrow{\partial'}\mathbb Z[t]\mathbf e_n\to0$ 且 $\partial'\partial=0$，则 $\partial'(\partial\mathbf e_e)=0$，与 Euler 恒等式所要求的 $\partial'(\partial\mathbf e_e)=L^\top z\,\mathbf e_n\ne0$（一般 $z$）矛盾。故字面复形与 Euler 恒等式不能同时成立；正确对象是带非零曲率的同伦三元组 $(P,E,L)$，边界配对给出标量 $1$（单点，非成对相消）。若走 Rees／分次读法，则 $L^\top E=1$ 必须在分次伴随中存活，不能读成零。
**R2327-A(iii)（归约）**：R2312-A(iv) 的六缺件在代数层收为单个三元组 $(P,E,L)$ 与标量 $1$；几何侧待构造的是一维缺陷模空间的半开紧化（一个边界点、权 $1$）：$\partial$ 的劈裂给出 $E$ 的像，$\partial'$ 的二次劈裂给出 $L$，边界成对给出 $L^\top E=1$。$\mathcal K$ 仍为 `CONDITIONAL`，其残余仍是乘积不等式 $ne\preceq ab+ac+bc+c^2+cn$。
**R2327-A(iv)（文献核对）**：arXiv:2311.00965 只证若干图上的 arboreal gas 负相关；2026-02-05 的公开报告摘要仍将 Kahn--Kalai 作为讨论对象，未给一般定理；故本弧不得引用外部闭包。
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
i0 = next(i for i, l in enumerate(lines) if l.startswith('最新 R = R2326-A'))
assert lines[i0 + 2].startswith('结论：') and lines[i0 + 4].startswith('下一步（唯一）：①')
NEW00 = [
    '最新 R = R2327-A：**$\Phi=P^\\top\\Phi P-(EL^\\top+LE^\\top)$ 与 $L^\\top E=1$（PROVED，sympy 零残差）**；R2312-A(iv) 的字面三词复形与 Euler 恒等式不相容（no-go），正确对象是带曲率 $1$ 的同伦三元组 $(P,E,L)$，六缺件在代数层收为这一个三元组。$\\mathcal K$ 仍为 `CONDITIONAL`；P1a 未达成；$(U)$ 未动。',
    '',
    '结论：$\\partial\'$ 的代数内容已定（秩一缺陷 $(E,L)$、边界权 $1$），几何侧只差半开紧化；$\\mathcal K$ 的残余仍是 $ne\\preceq ab+ac+bc+c^2+cn$，无一般证明。',
    '',
    '下一步（唯一）：① 构造一维缺陷模空间的半开紧化（一个边界点、权 $1$），使 $\\partial\'$ 与 $\\partial$ 在该紧化上成对；② 背景：乘积不等式 $ne\\preceq ab+ac+bc+c^2+cn$；③ 低优先：$(U)$ 的 F24 余项定号、Cao 条件化 $\\theta$、$\\bar\\pi$ 与 $\\mathcal D$。',
]
for l in NEW00: assert l.count('$') % 2 == 0, l[:60]
lines[i0:i0 + 5] = NEW00
s = '\n'.join(lines)

lines = s.split('\n')
j = next(i for i, l in enumerate(lines) if l.startswith('当前队首（2026-11-06，R2326-A 后）'))
NEWQ = ('当前队首（2026-11-06，R2327-A 后）：① 构造一维缺陷模空间的半开紧化（一个边界点、权 $1$），'
        '使 $\\partial\'$ 与 $\\partial$ 成对（R2327-A(iii) 的代数接口已给）；② 背景：乘积不等式 '
        '$ne\\preceq ab+ac+bc+c^2+cn$（即 $C_h$ 两格支配）；③ 低优先：$(U)$ 的 F24 余项定号、Cao 条件化 $\\theta$、'
        '$\\bar\\pi$ 与 $\\mathcal D$。两项两轮无实质推进则回到 $(L)$ 的层熵律。历史分层路线保留如下，不再作为主攻。')
assert NEWQ.count('$') % 2 == 0
lines[j] = NEWQ
s = '\n'.join(lines)

lines = s.split('\n')
k = next(i for i, l in enumerate(lines) if l.startswith('R2326 弧审稿结论'))
REV = ('R2327 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：$\\partial\'$ 的矩阵分解与字面复形否证把 '
       'R2312-A(iv) 的六缺件压成一个带曲率 $1$ 的同伦三元组，属结构定理与一致性审计级增量，仍不含 P1a 定理。'
       '硬伤：① 矩阵恒等式是常系数线性代数，增量在把它读成边界权 $1$ 而非零；② no-go 只否定字面未分次复形，'
       '分次／Rees 读法仍可兼容，须在几何构造中显式声明；③ 半开紧化只有代数接口，无构造；'
       '④ 文献核对不得替代证明；⑤ 下一轮起按队列攻半开紧化或回乘积不等式。')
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

bak = os.path.join(ROOT, 'logs', 'backups', '随机图去环数.md.r2327.bak')
os.makedirs(os.path.dirname(bak), exist_ok=True)
shutil.copy2(DOC, bak)
tmp = DOC + '.tmp'
with io.open(tmp, 'w', encoding='utf-8', newline='\n') as f:
    f.write(s)
os.replace(tmp, DOC)
print('backup', bak)
print('orig', (orig_lines, orig_bytes), 'new', (s.count('\n'), len(s.encode('utf-8'))),
      'delta', (s.count('\n') - orig_lines, len(s.encode('utf-8')) - orig_bytes))
