import sys
sys.stdout.reconfigure(encoding="utf-8")
p = "research/r1632_text.txt"
txt = open(p, encoding="utf-8").read()
blocks = txt.split("\n@@@\n")
b = blocks[0]
ins1 = r" 估计量与校验：样本内 OLS（$x$ 与 $z$ 各对 $(T_3,T_4,T_5,\log T_6,\lambda_n)$ 回归，$R^2_r$、$R^2_p$ 为相应拟合优度），恒等式 $\mathrm{corr}=A+B$ 逐块逐点闭合到 $10^{-15}$；标准误由图级 bootstrap 200 次给出，池化用逆方差加权。"
ins2 = r" 三块主表（$n$；$G$；$\kappa$；$\rho_\varepsilon$；$B$）：$39$；$508$ / $510$；$0.1236$ / $0.1162$；$+0.010$ / $-0.087$；$+0.0006$ / $-0.0055$。$42$；$608$ / $607$ / $208$；$0.1030$ / $0.1073$ / $0.1457$；$-0.226$ / $-0.247$ / $-0.202$；$-0.0138$ / $-0.0139$ / $-0.0133$。$45$；$239$ / $239$ / $95$；$0.1070$ / $0.1105$ / $0.1443$；$-0.214$ / $-0.347$ / $-0.083$；$-0.0134$ / $-0.0209$ / $-0.0050$。"
a1 = "按逆方差池化。"
a2 = " (iii) 子采样标定。"
assert b.count(a1) == 1 and b.count(a2) == 1
b = b.replace(a1, a1 + ins1).replace(a2, ins2 + a2)
blocks[0] = b
for i, x in enumerate(blocks):
    assert "\n" not in x and "$" in x or True
    assert x.count("$") % 2 == 0, (i, x.count("$"))
out = "\n@@@\n".join(blocks)
open(p, "w", encoding="utf-8").write(out)
print("block lens", [len(x) for x in blocks], "total", len(out))
print("body $", blocks[0].count("$"), "ledger pipes", blocks[1].count("|"), "appendix pipes", blocks[2].count("|"))
