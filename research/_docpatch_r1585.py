
# -*- coding: utf-8 -*-
import io, shutil, time
P='随机图去环数.md'
shutil.copy2(P,'logs/backups/随机图去环数.md_pre_r1585_%s.md'%time.strftime('%Y%m%d_%H%M%S'))
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
hit=[i for i,l in enumerate(L) if l.startswith('**R1582-A（互补对重组 no-go')]
assert len(hit)==1, hit
i=hit[0]
add=('（**R1585-A no-go**：$\\mathrm{corr}:=\\mathrm{TOT}-S_{\\rm both}$ 并不恒为形状，脚本 research/r1585a_corr.py 的 $40$ 个 $d=4$ 样本中 $38$ 个形状、$2$ 个失败；例 $n=7$ 图 $E=\\{(0,3),(2,6),(4,5),(3,4),(2,3),(5,6),(4,6),(1,5),(0,6),(1,3)\\}$、$z=3$ 给 $S=(40,-40)$、$\\mathrm{TOT}=(56,-64)$、$\\mathrm{corr}=(16,-24)$，故 $\\Delta(\\mathrm{TOT})=-8\\ne0=\\Delta(G)$。即补对重组既非逐项恒等（R1582-A 的 $d=4$ 失败），也不保 $\\Delta$-分量 $\\Longrightarrow$「$\\Delta(G)=\\sum_{\\{F,\\bar F\\}}\\Delta(\\hat G_F)$」这条把残差类压到 $n-1$ 顶点的路线判死。）')
L[i]=L[i]+add
s='\n'.join(L)
io.open(P,'w',encoding='utf-8',newline='').write(s)
print('bytes',len(s.encode('utf-8')),'split',len(L))
print('odd-$',[k+1 for k,l in enumerate(L) if l.count('$')%2==1])
h=io.open('research/HANDOFF.md','r',encoding='utf-8').read()
old='① corr 按颜色拆并与 $d-1$ 点律/终端叶律对接，或带权重组 $\\sum w_f\\mathrm{TOT}_f$'
new='① corr 按颜色拆并与 $d-1$ 点律/终端叶律对接（**R1585-A no-go**：corr 不恒形状、补对重组不保 $\\Delta$，「$\\Delta(G)=\\sum\\Delta(\\hat G_F)$」路线判死）'
assert old in h, h[:400]
h=h.replace(old,new)
io.open('research/HANDOFF.md','w',encoding='utf-8',newline='').write(h)
print('handoff ok')
