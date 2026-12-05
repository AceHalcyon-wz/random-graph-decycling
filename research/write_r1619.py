# -*- coding: utf-8 -*-
"""把 R1619 落盘到 随机图去环数.md：正文行 + §9.5 台账行 + 附录 A 索引行 + §8.5 两处行尾追加。"""
import shutil, time, sys, io
P = r"D:/Users/15272/Desktop/AI4MATH/随机图去环数.md"
BODY = r'''**R1619（(A4) $\mathrm{ratio}$ 的 $\sqrt n$ 标度律 $\mathrm{ratio}-1=C n^{-1/2}$、$C=0.2107\pm0.0084$；推翻 R1618(iv)「无趋 $1$ 分辨信号」、复原 P1a 指针；$d{=}4$ 阈值 $b(4){=}1/3$ 的紧半边获数值支撑）** 新拟合（\`research/r1619a_scaling.py\`，日志 \`logs/r1619a_scaling.log\`；读数由 \`research/r1618d_ratio.py\`/\`r1618d2_ratio.py\` 产出）。(i) **数据**（$d{=}4$、$k=2n/3$、CM$+$swap；括号 $=$ 图数）：$\mathrm{ratio}=1.05880(300)/1.05905(300)/1.05124(300)/1.04448(300)/1.04609(100)/1.03630(140)$（$n{=}12/15/18/21/24/27$），jackknife $\mathrm{SE}=0.0055/0.0054/0.0044/0.0040/0.0057/0.0045$；$n{=}30$（$6$ 图）$1.0387$（无 SE，仅作链外核对）。(ii) **标度律**：$(\mathrm{ratio}-1)\sqrt n=0.2037/0.2287/0.2174/0.2038/0.2258/0.1886$ 六点**无趋势**（pull $-0.95$–$+0.87$）；加权均值（权重 $1/(\mathrm{SE}\sqrt n)^2$）$C=0.2107\pm0.0084$、$\chi^2=2.35$（$5$ dof，$p\approx0.80$）、留一 $C=0.2071$–$0.2140$；链外 $n{=}30$ 值 $0.2120$ 相容 $\Longrightarrow$ **$\mathrm{ratio}-1=C n^{-1/2}$**。自由指数加权对数拟合 $p=0.560\pm0.154$（$C=0.252$）$\Rightarrow$ $p{=}1/2$ 在 $1\sigma$ 内；备择律：常数律（$p{=}0$）$C=0.0482$、$\chi^2=16.4/5$（$p\approx0.006$，**判死**）、$p{=}1/4$ $C=0.101$、$\chi^2=6.7/5$（可接受但与自由指数差 $2\sigma$）、$p{=}1$ $\chi^2=11.1/5$（边缘否）。(iii) **判决（推翻 R1618(iv)）**：R1618(iv) 记「$n{=}12\to30$ 仅降 $0.02$、无随 $n$ 趋 $1$ 的分辨信号」，实为当时读数精度不足（$40$ 图/点、$\mathrm{SE}\sim0.011$）；把 $n{=}27$ 加图到 $140$（$\mathrm{SE}$ 减半）后趋势被分辨：**$\mathrm{ratio}-1\downarrow0$，唯速率 $n^{-1/2}$**（$n{=}30$ 余量 $3.8\%$、$n{=}10^4$ 才 $0.2\%$）。故 P1a 指针「$\mathrm{ratio_{pf}}\to1$」**恢复成立**并附速率与常数，R806-A 行尾的「ratio 有界 $\le1.06$」读法**作废**。(iv) **机制（启发式，非证明）**：$\mathrm{ratio}-1=\mathrm{Var}(X)/\mathbb E[X]^2$（$X{=}\#$pf $k$-集），联合重叠权重 $w(r)$（两独立 $k$-集交分布）宽 $\Theta(\sigma\sqrt n)$，而中区剖面偏移亦为 $O(n^{-1/2})$（$|t|\le0.7$ 处 $(\rho-1)\sqrt n=-1.4$–$-2.1$，$n{=}18$–$30$ 近常数）$\Longrightarrow$ $\mathrm{ratio}-1=O(n^{-1/2})$ 与「LD 展开的 $O(n^{-1/2})$ 前因子阶」一致；R1599 的「中区 $O(1)$ 项裁决」结论不变，唯该 $O(1)$ 项本身带 $n^{-1/2}$ 偏移。(v) **诚实边界**：剖面塌缩**未**确立——$(\rho-1)\sqrt n$ 对 $t=(r-r^*)/\mathrm{sd}$ 在 $|t|\lesssim1$ 近似常数，但固定 $t$ 的翼部随 $n$ 增长（$t\approx2$：$n{=}21$ 的 $+0.8$ $\to$ $n{=}30$ 的 $+42$），故本律不得当作 $1/n$ 律的结构证明；样本 $6$ 点、$n\le30$、单一 $(d,k)$ 路径与单一图族（CM$+$swap），$p$ 的自由度仅 $1.5$ 个量级。(vi) **(A4) 后果 $+$ 下一动作**：$\mathbb P[X>0]\ge\mathbb E[X]^2/\mathbb E[X^2]=1/(1+Cn^{-1/2})\to1$（$n{=}30$：$\ge0.963$；$n{=}100$：$\ge0.979$）；而鸽笼式无条件给 $\alpha_1\le2/3$（pf $A$：$s=4k-2e(A)\ge2k$、$s\le4(n-k)\Rightarrow k\le2n/3$，与 R1618(i) 的饱和结构互为印证），故本律正是 $d{=}4$ pf 阈值**紧半边**（$\alpha_1\ge2/3$ whp，即 $b(4){=}1/3$ 的「$\le$」半边）在数值面的支撑；解析靶细化为「证 $\mathrm{Var}(X)/\mathbb E[X]^2=O(n^{-1/2})$」（比 R1618(vi) 的「联合 LDP」弱一档、比「$O(1)$ 因子」强）。**判别性实验**：$n{=}36$ 预测 $\mathrm{ratio}-1=0.0351$ vs 常数律 $0.048$–$0.059$（差 $0.013$–$0.024$，需 $\mathrm{SE}\le0.006$）；更经济的独立族 $=d{=}5$ 的对应饱和点 $k=\lfloor5n/8\rfloor$（鸽笼 $s\ge3k$、$s\le5(n-k)$）同律检验。｜\`研究数据：logs/r1619a_scaling.log + research/r1619a_scaling.py + logs/r1618d2_ratio.log\`'''
LEDGER = r'''| R1619 | (A4) $\mathrm{ratio}$ 的 $\sqrt n$ 标度律：$\mathrm{ratio}-1=C n^{-1/2}$、$C=0.2107\pm0.0084$（$n{=}12$–$27$，$\chi^2{=}2.35/5$，留一 $0.207$–$0.214$）；自由指数 $p{=}0.56\pm0.15$；常数律 $\chi^2{=}16.4/5$ 判死 $\Longrightarrow$ 推翻 R1618(iv)、P1a 指针「$\to1$」复原；$d{=}4$ 阈值 $b(4){=}1/3$ 紧半边获数值支撑（$\mathbb P[X>0]\ge0.963$ @ $n{=}30$） | 样本 $6$ 点、$n\le30$、$p$ 仅 $1.5$ 量级；翼部剖面塌缩未立；$n{=}30$（$26$ 图）与 $d{=}5$ 同构点待跑；解析证明未给 |'''
APPENDIX = r'''| R1619 | 见正文（$\sqrt n$ 标度律拟合） | \`COMPUTATIONALLY_VERIFIED｜research/r1619a_scaling.py\` |'''
APP1 = r'''（R1619 再更正：R1618(iv) 的「有界 $\le1.06$」读法作废——$\mathrm{ratio}-1=C n^{-1/2}$、$C=0.2107\pm0.0084$（$n{=}12$–$27$，$\chi^2{=}2.35/5$）⟹ 本句「$\to1$」箭头成立，速率 $n^{-1/2}$）'''
APP2 = r'''（R1619：$d{=}4$ 饱和点 $k{=}2n/3$ 上 $\mathrm{Var}(X)/\mathbb E[X]^2=C n^{-1/2}\to0$、$\mathbb P[X>0]\ge1/(1+Cn^{-1/2})\to1$ ⟹ $b(4){=}1/3$ 的「$\le$」半边在数值面成立；解析靶细化为证 $\mathrm{Var}(X)/\mathbb E[X]^2=O(n^{-1/2})$）'''

raw = open(P, "rb").read()
bk = "D:/Users/15272/Desktop/AI4MATH/logs/backups/随机图去环数." + time.strftime("%Y%m%d_%H%M%S") + ".md"
shutil.copy2(P, bk)
lines = raw.split(b"\n")
txt = [l.decode("utf-8") for l in lines]
n0, bytes0 = len(txt), len(raw)
cr0 = raw.count(b"\r")
print("before: lines=%d bytes=%d CR=%d" % (n0, bytes0, cr0))

def find(pred, name):
    hits = [i for i, t in enumerate(txt) if pred(t)]
    if len(hits) != 1:
        sys.exit("ANCHOR FAIL %s: %d hits" % (name, len(hits)))
    return hits[0]

i_body = find(lambda t: t.startswith("**R1618（"), "body R1618")
i_led  = find(lambda t: t.startswith("| R1618 |") and "联合 LDP 解析式未导出" in t, "ledger R1618")
i_app  = find(lambda t: t.startswith("| R1618 |") and "见正文（饱和律" in t, "appendix R1618")
i_r806 = find(lambda t: "归约定理 R806-A" in t, "R806-A")
i_hard = find(lambda t: "**剩余硬步**" in t, "剩余硬步")
print("anchors:", i_body+1, i_led+1, i_app+1, i_r806+1, i_hard+1)

# 1) §8.5 行尾追加（不改行数）
assert "R1619" not in txt[i_r806] and "R1619" not in txt[i_hard]
txt[i_r806] = txt[i_r806] + APP1
txt[i_hard] = txt[i_hard] + APP2

# 2) 插入（自下而上，避免索引漂移）
for idx, new in sorted([(i_app, APPENDIX), (i_led, LEDGER), (i_body, BODY)], reverse=True):
    txt.insert(idx+1, new)

out = "\n".join(txt).encode("utf-8")
for nm, tx in [("BODY", BODY), ("LEDGER", LEDGER), ("APPENDIX", APPENDIX), ("APP1", APP1), ("APP2", APP2)]:
    assert "\r" not in tx and "\n" not in tx, "newline/CR inside " + nm
    assert len(tx) > 40, "too short " + nm
assert out.count(b"\r") == cr0, "CR count changed"
open(P, "wb").write(out)
print("after : lines=%d bytes=%d (+%d) CR=%d" % (len(txt), len(out), len(out)-bytes0, out.count(b"\r")))
print("backup:", bk)
