# -*- coding: utf-8 -*-
import io
import shutil

DOC = r'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
A = '### 10.3 缺口总表（GAP）'
ADD = r'''路线评估修正（R2377-A）：撤销"per-edge 判据 $\partial_e\Phi\ge0$ 低于 $\mathcal K$ 一档"的评估。该判据在终端边情形等价于 (TE)，而 (TE) 的两条单面分解各留 $-t$ 型坏项、坏例在 $m=2..7$ 无界，两条普适单面不等式 $N_2,P_1$ 均未得证，收缩单调性又被证明只等价于同族混合不等式；故 (TE) 已卡在与 $\mathcal K$ 同层的混合不等式。禁止再把 per-edge 当作"易证中间目标"，也禁止据此把主线算力从 $\mathcal K$ 的其它形态转移过去。

'''

raw = io.open(DOC, encoding='utf-8', newline='').read()
shutil.copy2(DOC, r'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-08_r2377b.md')
j = raw.index(A)
out = raw[:j] + ADD + raw[j:]
assert out.count(A) == 1
assert out.count('|') == raw.count('|')
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(out)
print('ok', len(out.encode('utf-8')) - len(raw.encode('utf-8')))
