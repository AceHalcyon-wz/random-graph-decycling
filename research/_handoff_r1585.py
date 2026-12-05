
# -*- coding: utf-8 -*-
import io
P='research/HANDOFF.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
idx=[i for i,l in enumerate(L) if l.startswith('1. 残差类：$\\mathrm{corr}$')]
assert len(idx)==1, idx
i=idx[0]
L[i]=('1. 残差类：$\\mathrm{corr}$ 按颜色（两树同 $A$/同 $B$）拆分 → 与度 $d-1$ 点律或"终端删点律"对接。'
      '**注意 R1585-A no-go（已入档）**：$\\mathrm{corr}$ 不恒为形状、互补对重组不保 $\\Delta$-分量（反例 $\\Delta(\\mathrm{TOT})=-8\\ne0$），'
      '故「$\\Delta(G)=\\sum_{\\{F,\\bar F\\}}\\Delta(\\hat G_F)$ 压到 $n-1$ 顶点」路线判死；带权重组须先验证 $\\Delta$-守恒。')
s='\n'.join(L)
io.open(P,'w',encoding='utf-8',newline='').write(s)
print('ok bytes',len(s.encode('utf-8')))
