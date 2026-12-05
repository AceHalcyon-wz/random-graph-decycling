import sys
sys.stdout.reconfigure(encoding="utf-8")
p="research/gen_r1635_text.py"; s=open(p,encoding="utf-8").read()
anchor = r"其归因权重不可与 $T_3,T_4$ 同列。"
add = r"其归因权重不可与 $T_3,T_4$ 同列。图内可解释度另给一个侧面：逐图回归的平均 $R^2$ 为计数层 $0.908/0.897/0.889/0.895/0.884$、过滤层 $0.581/0.669/0.730/0.801/0.784$、净层 $0.439/0.477/0.523/0.643/0.689$（$n=24,30,36,42,45$）⟹ 局部环数与 $\lambda_n$ 在**图内**就能解释计数层涨落的约 $89\%$（近饱和），但净层只剩 $44\%$–$69\%$，差额全在过滤层；这正是 R1629 定位的残差相干 $\rho_\varepsilon$（$n\ge42$ 时约 $-0.2$）在干预设计下的对应物。"
assert s.count(anchor)==1
s=s.replace(anchor, add)
open(p,"w",encoding="utf-8").write(s); print("patched (iv)")
