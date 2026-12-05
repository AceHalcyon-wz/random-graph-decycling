# -*- coding: utf-8 -*-
import io

ADD = r'''
### R2369-A 脚本（2026-11-08；T 的行列式坍缩、税账本与两条 no-go）

- `r2369/gates_r2369.py` — R2369-A 主门：$\mathcal T_G(u,y)=\det(yI+uL_G)$ 的 sympy 符号残差 $0$（$7$ 具名图含一条平行边、另 $24$ 张随机图 $n\le8$、$m\le13$）；税账本在 $K_3,P_4,C_4,K_4,\theta_{222},\Theta_4$ 与一多重图上 $\mathrm e^{\text{残差}}-1=0$；判别性 control 拒绝 $\det(uI+yL)$ 与 $\det(yI+uA_G)$；含 $U$-展开纤维矩阵的精确 Fraction PSD 判定与有理见证。JSON `finiten/r2369_tau_identity_tax_psd.json`。
- `r2369/tau_convention_gate.py` — 口径裁决：$K_3$ 与 $\Theta_N$ 在"含孤立点分量"与"只计被覆盖分量"两口径下的精确值，用以确认 R2368-A(ii) 闭式属前者、R2366-A(iii) 的 $K_3$ 值属后者；不得混用。
- `r2369/u_gram_psd.py` — $U$-展开纤维矩阵 $\tilde M_{ST}=\frac12[B(v_S,v_T)+B(v_T,v_S)]$ 的构造与精确主子式判定；被 gates 的 G3 复用为 $\vert U\vert=2$ 的负见证来源。
- `r2369/sandwich_bias_region.py` — $\Delta/Z^2=p_ap_b+p_c-p_e(p_c+p_n)$ 的两侧界（两侧均为恒等式级重排，非新估计）与 $\lbrace p_e\le p_c\rbrace$ 区的显式余量；其中"零集落在偏置区"的候选在无边图等退化实例上失败，仅作诊断留档。JSON `finiten/r2370_sandwich_bias_region.json`。
'''

p = 'research/README.md'
s = io.open(p, encoding='utf-8', newline='').read()
io.open(p, 'w', encoding='utf-8', newline='\n').write(s + ADD)
print('appended bytes', len(ADD.encode('utf-8')))
