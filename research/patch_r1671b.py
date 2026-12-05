# -*- coding: utf-8 -*-
import shutil, time
P = "D:/Users/15272/Desktop/AI4MATH/随机图去环数.md"
raw = open(P,'rb').read()
assert raw.count(b'\r')==104, raw.count(b'\r')
md = raw.decode('utf-8')
lines = md.split('\n')
N0 = len(lines)

def rep(s, old, new, tag):
    c = s.count(old)
    assert c==1, (tag, c, old[:70])
    return s.replace(old,new)

bi = next(i for i,l in enumerate(lines) if l.startswith('**R1671（'))
li = next(i for i,l in enumerate(lines) if l.startswith('| R1671 | (A4'))
ai = next(i for i,l in enumerate(lines) if l.startswith('| R1671 | 见正文'))
hi = next(i for i,l in enumerate(lines) if l.startswith('- **剩余硬步**'))
b, l, a = lines[bi], lines[li], lines[ai]

b = rep(b, r" 与 Laplace 常数 $\sqrt5$，以及", r"、Laplace 只定阶而常数由精确序列定为 2，以及", "title")
b = rep(b, r"(iv) Laplace 机制与 $\sqrt5$。", r"(iv) 常数层面：机制、以及一个被否决的估计。", "iv-head")
b = rep(b, r"故 $\mathrm{ratio_{RAW}}\to(1-\frac49|R''|)^{-1/2}=(1-\frac45)^{-1/2}=\sqrt5=2.236067977$，即 RAW 族的二阶矩过剩是常数 $\sqrt5-1=1.236067977$，与 $n^{-1/2}$ 律在定性上正相反。这个数只用到 $|R''|=9/5$；完整前因子含 $s$-依赖的 $O(1)$ Stirling 项（线性项会平移高斯中心），故 (v) 的有限 $n$ 序列只能读作「趋于一个 $>1$ 的常数」，常数的最终定值待前因子展开。",
 r"于是 RAW 族过剩的阶确定为 $O(1)$，这正是「无 $n^{-1/2}$ 律」的定量内容。但常数不能只由 $|R''|$ 决定：$N_s$ 与剖分计数 $\mathrm{count}$ 的 $O(1)$ 前因子在窗口内不可忽略（$s$-依赖的 Stirling 项还会平移高斯中心），故 $(1-\frac49|R''|)^{-1/2}=(1-\frac45)^{-1/2}=\sqrt5=2.236067977$ 只是把前因子当 0 阶量的估计。本文前一版本据此写过「过剩 $\to\sqrt5-1=1.236067977$」；本轮的精确扩张序列（见 (v′)）把它证伪：极限是 $\mathrm{ratio_{RAW}}=2$，即过剩恰为 1。判别式极简：$n=1200$ 时过剩已达 0.989119，若极限为 1.2361 则 $n\ge1200$ 还须再涨 0.247，而实测每 $\Delta n=300$ 的增量已降到 $3.4\times10^{-3}$ 且仍在快速递减。", "iv-body")
b = rep(b, r"单调上升、既无平台也无衰减：任何 $Cn^{-1/2}$ 拟合都会得到负的 $C$。$n\ge 240$ 后仍以慢于 $n^{-1/2}$ 的速率爬向 $\sqrt5-1$（局部对数斜率由 $n=48$ 的 0.28 降到 $n=1200$ 的 0.07），这与 (iv) 的 $O(1)$ 前因子修正相容；求和的主导重叠始终贴着 $s_{\mathrm{typ}}=m^2/n$。",
 r"单调上升、既无平台也无衰减：任何 $Cn^{-1/2}$ 拟合都会得到负的 $C$；求和的主导重叠始终贴着 $s_{\mathrm{typ}}=m^2/n$。 (v′) 扩张序列与极限值（本轮最终判定）。用 numpy 向量化同一精确公式（log 域累加避免溢出）推进到 $n=9600$（research/r1917_ratio_np.py → logs/r1917_ratio_big2.json），在 $n=48,96,600$ 与 (v) 的 r1915 值逐位一致（0.840711526/0.900962840/0.979027168）；ratio$-1$ 续为 $n=1800$ 0.9926509、$2400$ 0.9944513、$3600$ 0.9962758、$4800$ 0.9971973、$6000$ 0.9977532、$7200$ 0.9981251、$9600$ 0.9985914。三种判定：(a) 三参数拟合 $\mathrm{ratio}-1=A+cn^{-1/2}+en^{-1}$ 在最后 4–7 点给 $A=1.00004$–$1.00013$、$e=-12.5$–$-13.0$、$c\approx-0.01$（不显著）；(b) 固定 $A=1$ 的幂律拟合给 $p=0.99\pm0.01$、$c=12.0$–$12.6$；(c) 直接核对 $n=9600$：$1-12.6/9600=0.99869$ 对实测 0.99859。故 $\mathrm{ratio_{RAW}}-1\to1$，即 $\mathbb E[X^2]/\mathbb E[X]^2\to2$、相对方差 $\to1$，有限 $n$ 修正 $\approx-12.6/n$（自下方逼近）。这个 2 比任何幂律都干净，也解释 R1626 的 $\mathrm{exc_{pf}}/\mathrm{exc_{raw}}$ 为何由 0.83 降到 0.21（分母是 $\Theta(1)$、分子仍衰减）。", "v-tail")
b = rep(b, r"(vii) 结论与边界。RAW 族过剩为 $\Theta(1)$（Laplace 值 $\sqrt5-1$）给出 R1623", r"(vii) 结论与边界。RAW 族过剩为 $\Theta(1)$ 且极限恰为 1（$\mathrm{ratio}\to2$，早期 $\sqrt5-1$ 估计已由 (v′) 否决）给出 R1623", "vii-head")
b = rep(b, r"(c) (iv) 的常数需完整前因子。", r"(c) 极限恰为 2 的解析证明仍需前因子完整展开（现为 5 位数值加 $1/n$ 律，属强数值证据而非定理）。", "vii-c")

l = rep(l, r"Laplace 给 $\mathrm{ratio_{RAW}}\to\sqrt5$（$\sqrt5-1=1.2361$）；精确 CM 序列 $n=12..1200$ 单调升 $0.675\to0.989$ 无衰减",
 r"Laplace 只给阶 $O(1)$，常数由精确序列定：$\mathrm{ratio_{RAW}}-1\to1$（即 $\mathbb E[X^2]/\mathbb E[X]^2\to2$，修正 $\approx-12.6/n$；早期 $\sqrt5-1=1.2361$ 估计已被 $n\le9600$ 序列否决）；精确 CM 序列 $n=12..1200$ 单调升 $0.675\to0.989$ 无衰减", "ledger")
a = rep(a, r"$\sqrt5$ 的 Laplace 机制与前因子的未定处；CM 精确序列 $n\le1200$；",
 r"Laplace 只定阶、常数由扩张序列定为 2（早期 $\sqrt5$ 估计已否决，修正 $\approx-12.6/n$）；CM 精确序列 $n\le1200$ 并扩张到 $n=9600$；", "appendix")

hs = lines[hi]
j = hs.rfind('（R1671：')
assert j>0
newtail = r"（R1671：RAW 族（独立集/计数余集）二阶矩过剩是 $\Theta(1)$ 而非 $n^{-1/2}$——精确四块重叠计数机器（禁止类 $(1,1),(1,2),(2,2),(2,3),(3,3)$，唯一自由整数 $x=e_{13}$，$d=2,n=6$ 全匹配枚举逐位验证）、联合 LD 率极大恰在典型重叠 $\sigma^*=m/n$ 且 $R(m/n)=2r$ 到 30 位精度、$R''(\sigma^*)=-9/5$；更关键的是常数：精确 CM 序列扩张到 $n=9600$ 给出 $\mathrm{ratio_{RAW}}-1\to1$（即 $\mathbb E[X^2]/\mathbb E[X]^2\to2$，修正 $\approx-12.6/n$），故前一版本「Laplace $\Rightarrow\sqrt5=2.2361$」的估计已就地更正；简单图 MC 同向 ⟹ 与 R1623/R1626/R1628 合并，文档的 $C=0.2107n^{-1/2}$ 必须归属 PF 过滤层，RAW 层不产生任何幂律；下一步：把 $R(m/n)=2r$ 与 $R''=-9/5$ 提升为闭式证明，并展开前因子以解析证明极限恰为 2）"
lines[hi] = hs[:j] + newtail
lines[bi], lines[li], lines[ai] = b, l, a

assert len(lines)==N0, (len(lines),N0)
out = '\n'.join(lines)
data = out.encode('utf-8')
assert data.count(b'\r')==104
assert b.count('$')%2==0, b.count('$')
assert l.count('|')==4 and a.count('|')==4
assert l.count(chr(96))==2 and a.count(chr(96))==2
shutil.copy2(P, "D:/Users/15272/Desktop/AI4MATH/logs/backups/随机图去环数.%s.md" % time.strftime("%Y%m%d_%H%M%S"))
open(P,'wb').write(data)
print("B", len(raw), "->", len(data), "LF", N0)
print("body", len(b), "dollar", b.count('$'), "led", len(l), "app", len(a), "hard", len(lines[hi]))
print("R1671", out.count('R1671'), "sqrt5left", out.count(r"\sqrt5"))
