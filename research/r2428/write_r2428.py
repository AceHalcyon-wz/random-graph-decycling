# single atomic write for R2428-A: backup + prefix-anchored edits + delta report
import hashlib
import io
import os
import shutil

DOC = "随机图去环数.md"
IDX = "research/README.md"
BACKUP = "logs/backups/随机图去环数_2026-11-16_pre_r2428.md"

raw = io.open(DOC, encoding="utf-8", newline="").read()
b0 = len(raw.encode("utf-8"))
l0 = raw.count("\n")

os.makedirs(os.path.dirname(BACKUP), exist_ok=True)
shutil.copy2(DOC, BACKUP)
assert hashlib.sha256(io.open(BACKUP, "rb").read()).hexdigest() == \
       hashlib.sha256(io.open(DOC, "rb").read()).hexdigest(), "backup hash"

STATE_OLD = r"exact=最新 R = R2427-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 CONDITIONAL。"
STATE_NEW = "\n".join([
    r"exact=最新 R = R2428-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 CONDITIONAL。",
    r"exact=主靶：$(L)$ 侧 GAP-11 的 $\mathcal U_n$ 饱和，即 $\Pr_{p=\lambda/(1+\lambda)}[G[A]\ \mathrm{pf}]$ 的率；新增 $h$-向量尾部次指数性判据。",
    r"exact=已证／已否：全称有限图 $h_j=\binom{E_0+j-1}{j}$（$j<s_{\min}$）与首项 $-w_{s_{\min}}$；$h\ge0$、单负块、ULC 三路线否证；GAP-11 义务定位修正。",
    r"exact=机检边界：$n\le11$ 全 $2^n$ 子集、52 图 $h$-向量普查、24 松弛族精确点、54 载体点、sympy $s=3..9$ 残差 0、9 错解各 14 例拒。",
    r"exact=下一动作：① 给 $\Pr_p[\mathrm{pf}]$ 在 ER 上的率（绕开全图全称证书）；② $h$-向量尾部的图依赖内点证书；③ $[w^j]\hat Q/Q$ 的有限显号和接 $\sigma_B(\beta)$；④ $\delta_{\rm H}\le C$ 的结构证明。",
    r"exact=文档统计：见 R2428-A 块末 $(\Delta\text{行},\Delta B)$。",
])
assert raw.count(STATE_OLD) == 1, "state anchor not unique"
raw = raw.replace(STATE_OLD, STATE_NEW, 1)

GAP_OLD = r"剩余义务精确定为「构造达到 $H(\kappa_q)-o(1)$ 的 $\mathcal L_n$ 下界」"
GAP_NEW = (r"剩余义务按 R2428-A(xi) 修正为「上相物理点 $\mathcal L_n\to0$，义务在 "
           r"$\mathcal U_n$ 饱和，即 $\Pr_p[\mathrm{pf}]$ 的率」（原「构造 $\mathcal L_n$ 下界」"
           r"为口径错位，见 §11.2）")
assert raw.count(GAP_OLD) == 1, "gap anchor not unique"
raw = raw.replace(GAP_OLD, GAP_NEW, 1)

RBLOCK = r"""
[R2428-A]
object=$h$-向量坐标：$Q(w)=(1-w)^K I_H(w/(1-w))$ 的前 $s_{\min}$ 个幂基系数图无关、$(L)$ 的义务归到 $\mathcal U_n$
exact=(i) 对象与定义域：有限简单图 $G$（$n$ 顶点、$m$ 边），$N_k=\#\{A:\vert A\vert=k,G[A]\ \text{伪森林}\}$，$K=k_{\max}$，$E_0=n-K$，$s_{\min}=\min\{\vert B\vert:e(B)>\vert B\vert\}$，$w_{s_{\min}}=\binom n{s_{\min}}-N_{s_{\min}}$ 为最小尺寸极小非 pf 见证数；量词为一切 $E_0\ge1$ 且 $s_{\min}$ 存在的有限简单图；定义域为 P1a 定义域（§0.4(d)），无 surrogate gauge、无空腔读数、无终端标记、无 $\beta^\ast$ 入链。
exact=(ii) 恒等式（PROVED-全称、精确、无 $o(1)$）：$I_H(z)=\sum_{k\le K}N_kz^k=\prod_{\ell=1}^K(1-y_\ell z)$，$Q(w)=(1-w)^KI_H(w/(1-w))=\sum_{k\le K}N_kw^k(1-w)^{K-k}=\prod_{\ell=1}^K(1+w_\ell w)$，$w_\ell=-1-y_\ell$；$N_k=\binom nk$ 于 $k<s_{\min}$ 给 $I_H(z)\equiv(1+z)^n\pmod{z^{s_{\min}}}$，故 $p_r(y)=\sum_\ell y_\ell^r=(-1)^rn$ 于 $1\le r<s_{\min}$、$p_{s_{\min}}(y)=(-1)^{s_{\min}}n+s_{\min}w_{s_{\min}}$。
exact=(iii) 由 $p_r(w)=(-1)^r\sum_{j=0}^r\binom rj p_j(y)$（$p_0(y)=K$）与 $\sum_{j=0}^r\binom rj(-1)^j=0$ 得 $p_r(w)=(-1)^{r+1}E_0$ 于 $1\le r<s_{\min}$、$p_{s_{\min}}(w)=(-1)^{s_{\min}+1}E_0+(-1)^{s_{\min}}s_{\min}w_{s_{\min}}$；R2420-A 的 $p_1=E_0$、$p_2=-E_0$ 是 $r=1,2$ 特例。
exact=(iv) $\log Q(w)=\sum_{r\ge1}\frac{(-1)^{r+1}p_r(w)}r w^r=-E_0\log(1-w)-w_{s_{\min}}w^{s_{\min}}+O(w^{s_{\min}+1})$，故 $h_j:=[w^j]Q(w)=\binom{E_0+j-1}{j}$ 于 $0\le j<s_{\min}$、$h_{s_{\min}}=\binom{E_0+s_{\min}-1}{s_{\min}}-w_{s_{\min}}$；前 $s_{\min}$ 个 $h_j$ 显号正且与图无关，第一个图依赖项恰为 $-w_{s_{\min}}$。
exact=(v) 精确分解（内点、有限显号和）：$N_K=Q(1)=\sum_{j=0}^K h_j=\binom{E_0+s_{\min}}{s_{\min}}-w_{s_{\min}}+\sum_{j=s_{\min}+1}^{K}h_j$；由 R2189-A 的 $s_{\min}=\Theta(\log_\kappa n)$ whp 与 $E_0=\Theta(n)$，前缀 $\binom{E_0+s_{\min}}{s_{\min}}=\exp(\Theta((\log n)^2))=e^{o(n)}$。
exact=(vi) 瓶颈精确化（新）：$(L)\iff\sum_{j\ge s_{\min}}h_j=e^{o(n)}$；前缀本身次指数，故指数级相消全部发生在 $j\ge s_{\min}$ 的尾部且被减量为次指数；把 R2426-A 的「$\Theta(n)$ 个 $\Theta(1)$ 层项相消」定位到明确区间与明确被减量。
exact=(vii) 形式化 no-go（PROVED-obstruction）：显式松弛族锁 $N_k=\binom nk$（$k\le L$）、$N_{L+1}=\binom n{L+1}-1$、$N_k=\lfloor\binom nk\min(\mu_{k-1},e^{-\epsilon n})\rfloor$（$k\ge L+2$，$L=\Theta(\log n)$），全部满足 $N_k$ 整数、$0\le N_k\le\binom nk$、$\mu_k$ 非增、$s_{\min}=L+1$、$h_j=\binom{E_0+j-1}{j}$（$j\le L$）与 $h_{L+1}=\binom{E_0+L}{L+1}-1$；24 个精确实例上 $\frac1n\log N_K$ 取 $0.190972$ 至 $0.550569$，故低阶图无关刚性到 $\Theta(\log n)$ 阶加纯归一化约束整族不交付 $(L)$；把 R2421-A 的 $L=3$ 推到 $L=\Theta(\log n)$。
exact=(viii) 跨模型税起点（PROVED-精确）：$\hat Q(w)=\sum_{k\le n}\tau_k w^k(1-w)^{n-k}$（$\tau_k$ 为 $\det(I+\lambda L_G)$ 的 all-minors 系数，R2422-A），$\hat e_1=2m-n$、$e_1=E_0$，故 $[w^1]\frac{\hat Q}{Q}=\hat e_1-e_1=2m-2n+K=2r(G)-2\,\mathrm{comp}(G)+K$；顶点 pf 侧前 $s_{\min}$ 个幂基系数图无关，谱侧 $j=1$ 已图依赖，口径税自第一阶起显形。
exact=(ix) $h$-向量非负性否证（COMPUTATIONALLY_VERIFIED 加显式见证）：伪森林单纯复形 $\mathcal A=\{A:G[A]\ \mathrm{pf}\}$ 的 $h$-向量即 (iv) 的 $h_j$；52 个非退化精确实例中 38 个含负分量，首个负位置 $\ge s_{\min}$（26 例恰在 $s_{\min}$、11 例在 $s_{\min}+1$、1 例在 $s_{\min}+2$），故「$N_K=\sum_jh_j$ 为显号正和」为假，排除此前未排除的 $h$-非负证书路线。
exact=(x) 符号变号否证：$h_j$ 的非零符号序列变号次数可达 3，显式见证 er_n10_c3_s1 给 $h=[1,2,3,4,1,-20,13,-2,0]$，故「单个负块／一次变号」亦为假；对数凹 $h_j^2\ge h_{j-1}h_{j+1}$ 在 51/52 成立但含负分量时右端常为负、属平凡，唯一违例 er_n9_c3_s3 给 $h=[1,2,3,4,-5,-2,-6,4]$（$j=5$ 处 $4<30$），ULC 在此坐标不计为进展。
exact=(xi) statement fidelity 修正（PROVED-精确）：$\mathcal L_n=\frac1n\log\frac{Z}{N_K\lambda^K}$、$\mathcal U_n=\frac1n\log\frac{(1+\lambda)^n}{Z}$、$Z=\sum_kN_k\lambda^k$，恒等式 $\Sigma_n-\mathcal L_n-\mathcal U_n=\frac1n\log N_K$（$\Sigma_n=\log(1+\lambda)-\frac Kn\log\lambda$）在 54 个精确有理点上残差 $\le10^{-60}$；$\lambda=10^{19}$（上相 $\lambda\ge\lambda^\ast$）给 $\mathcal L_n\equiv0$、$\mathcal U_n=\Sigma_n-\frac1n\log N_K$ 于 9/9 非退化图，故物理点全部义务由 $\mathcal U_n$ 承担，$(L)\iff\Pr_{p=\lambda/(1+\lambda)}[G[A]\ \mathrm{pf}]=e^{-\Sigma_n n+o(n)}$。
exact=(xii) 撤回（§11.2 同步）：§10.3 GAP-11 四更新（R2409-A）的「剩余义务精确定为构造达到 $H(\kappa_q)-o(1)$ 的 $\mathcal L_n$ 下界」按 (xi) 为口径错位，替代为「上相物理点 $\mathcal L_n\to0$，义务在 $\mathcal U_n$ 饱和，即 $\Pr_p[\mathrm{pf}]$ 的率」；R2407-A(iv) 两相位率定理、R2409-A(ii) min 表示与三条 no-go 不受影响。
status=PROVED;GAP;FALSE;COMPUTATIONALLY_VERIFIED
gate=research/r2428/rigid_power_sums.py;research/r2428/hvector_sign.py;research/r2428/carrier_roles.py;decycling_results/finiten/r2428_rigid_power_sums.json;r2428_hvector_sign.json;r2428_carrier_roles.json;logs/r2428_stdout.log;logs/r2428_hv_stdout.log
source=R2412-A;R2414-A;R2420-A;R2421-A;R2422-A;R2426-A;R2427-A;R2409-A;R2407-A;R2189-A
exact=门：$n\le11$ 全 $2^n$ 子集并查集引擎加 sympy 多项式展开加 Newton 幂和递推加符号 $s=3..9$ 残差 0 四引擎对撞；20 非退化图全过、6 个 $\mu_K=1$ 退化类剔除；9 个故意错解各被 14 实例拒绝；$h$-向量 52 实例 4 个口径错解分别被 52/52/48/52 例拒绝；松弛族 24 点全精确 Fraction；载体 54 点全精确有理，mpmath 仅作率展示不入门。
exact=适用与残余：(ii)–(iv) 属 $N_k$ 序列的二项反演投影，与 R2427-A 的 $\Sigma_k=\delta_{k,K}$ 同型，整体系数反演不提供独立杠杆（平凡性已声明）；增量在 (v)(vi)(vii)(viii)(xi)(xii)；(v) 的前缀 $e^{o(n)}$ 依赖 $s_{\min}=\Theta(\log_\kappa n)$ whp 与接触 $K/n\to\kappa$（§2.3 仅 COMPUTATIONALLY_VERIFIED）；(ix)(x) 普查以 $n\le10$ 为主，率级外推未验；未证 $(U)$／$(L)$／P1a，未触及 Bethe 层 $\tilde F_B-F_B$ 的 $o(n)$ 相消。
exact=@@DELTA@@
"""
anchor = "[S2.5] 2.5 三枚障碍与同源核"
assert raw.count(anchor) == 1, "R-block anchor not unique"
raw = raw.replace(anchor, RBLOCK.strip("\n") + "\n\n" + anchor, 1)

QUEUE_NEW = (r"exact=队首（R2428-A 后）：① 在 ER 系综上给 $\Pr_{p=\lambda/(1+\lambda)}[G[A]\ \mathrm{pf}]$ 的率，"
             r"绕开全图全称证书并闭合 $\mathcal U_n$ 饱和；② 给 $h$-向量尾部 $\sum_{j\ge s_{\min}}h_j$ 的图依赖内点显号证书，"
             r"并在 R2428-A(vii) 松弛族上验证不成立；③ 把 $[w^j]\hat Q/Q$ 的跨模型税写成 $\tau_k-N_k$ 的有限显号和，"
             r"接 $\sigma_B(\beta)$ 的 $o(n)$ 相消；④ 重提 $\delta_{\rm H}\le C$ 的结构证明；⑤ 用 R2426-A 率对偶作诊断。"
             r"禁止再用 $h$-向量非负性、单负块、ULC、低阶幂和加纯约束族（R2428-A(vii)(ix)(x)）。")
qanchor = "exact=历史队首（R2421-A 后）："
assert raw.count(qanchor) == 1, "queue anchor not unique"
raw = raw.replace(qanchor, QUEUE_NEW + "\n" + qanchor, 1)

RETRACT = (r"exact=旧值→替代（R2428-A）：§10.3 GAP-11 四更新（R2409-A）原写「剩余义务精确定为构造达到 "
           r"$H(\kappa_q)-o(1)$ 的 $\mathcal L_n$ 下界」；替代为「上相物理点 $\lambda\ge\lambda^\ast$ 有 "
           r"$\mathcal L_n\equiv0$，全部义务由 $\mathcal U_n$ 饱和承担，即 $\Pr_p[\mathrm{pf}]$ 的率」，"
           r"由 R2428-A(xi) 的 54 精确有理点与 $\lambda=10^{19}$ 的 9/9 非退化图给出；R2407-A(iv)、"
           r"R2409-A(ii) 与三条 no-go 不受影响。")
ran = "[S11.3] 11.3 口径与实现踩坑（D 表精简）"
assert raw.count(ran) == 1, "retraction anchor not unique"
raw = raw.replace(ran, RETRACT + "\n\n" + ran, 1)

REVIEW = (r"exact=档次：中科院二区偏上的跨模型精确恒等式加 statement fidelity 修正，不推进 $(U)$／$(L)$／P1a 完成；"
          r"价值在把 $(L)$ 的义务从 $\mathcal L_n$ 下界精确重定位到 $\mathcal U_n$ 饱和，并给 $h$-向量尾部一个可判定的率级靶。"
          r"硬伤：H1 (ii)–(iv) 恒等式是 $N_k$ 二项反演投影的定义级重排，与 R2427-A 的 $\Sigma_k=\delta_{k,K}$ 同型，优先权让出，"
          r"增量只能表述为 (v)(vi)(vii)(viii)(xi)(xii)；H2 (v) 前缀 $e^{o(n)}$ 条件于 $s_{\min}=\Theta(\log_\kappa n)$ whp 与接触 $K/n\to\kappa$（§2.3 仅 COMPUTATIONALLY_VERIFIED），"
          r"不得写成无条件定理；H3 (vii) 松弛族不是图可实现序列，no-go 只排除「低阶刚性加纯归一化约束」证书族，"
          r"不得读作 $(L)$ 为假或图依赖证书不存在；H4 (ix)(x) 普查以 $n\le10$ 为主，符号变号次数上界未证；"
          r"H5 (xi) 的 $\lambda=10^{19}$ 是有限有理标度而非空腔 $\beta^\ast$，仅作上相判定，空腔读数不入链；"
          r"H6 判别性 control 部分从恒等式部件扰动、与命题同源，但全 $2^n$ 子集并查集、sympy 展开、Newton 递推、符号 $s=3..9$ 四引擎对撞与 9 个故意错解提供非同源判别；"
          r"H7 (viii) 的 $\hat Q/Q$ 只在 $j=1$ 给出有限和，更高阶税的显号和未给，$\sigma_B(\beta)$ 的 $o(n)$ 相消未触及；"
          r"H8 statement fidelity：$\mathcal L_n\equiv0$ 不得读作 GAP-11 已闭合，$\Pr_p[\mathrm{pf}]$ 的率仍未给出。"
          r"升档：把 $\Pr_p[\mathrm{pf}]$ 写成 ER 加 Bernoulli 子集的一阶矩并给其率，或给 $\sum_{j\ge s_{\min}}h_j$ 的内点显号证书。")
revan = "[S12] 12 当前状态、依赖地图与下一步"
assert raw.count(revan) == 1, "review anchor not unique"
raw = raw.replace(revan, REVIEW + "\n\n" + revan, 1)

b1 = len(raw.encode("utf-8"))
l1 = raw.count("\n")
delta = r"$(\Delta\text{行},\Delta B)=(+%d,%+d)$" % (l1 - l0, b1 - b0)
assert raw.count("@@DELTA@@") == 1, "delta placeholder"
raw = raw.replace("@@DELTA@@", delta, 1)

# format guards
assert "\r" not in raw, "CR found"
assert "\t" not in raw, "TAB found"
assert raw.count("|") == 0, "U+007C pipe found"
assert raw.count("$") % 2 == 0, "unbalanced dollar"
assert raw.count("[R2428-A]") == 1, "R block not unique"

tmp = DOC + ".r2428.tmp"
with io.open(tmp, "w", encoding="utf-8", newline="\n") as f:
    f.write(raw)
os.replace(tmp, DOC)

# script index (single batch, §3.4)
idx = io.open(IDX, encoding="utf-8", newline="").read()
IDX_ADD = r"""

### R2428-A 脚本（2026-11-16；$h$-向量刚性、符号结构与载体角色）

- `r2428/rigid_power_sums.py` — 主门：$h_j=\binom{E_0+j-1}{j}$（$j<s_{\min}$）、$h_{s_{\min}}=\binom{E_0+s_{\min}-1}{s_{\min}}-w_{s_{\min}}$、$N_K$ 内点分解、24 点松弛族形式化 no-go、跨模型税 $[w^1]\hat Q/Q=2m-2n+K$；sympy $s=3..9$ 残差 0、20 非退化图四引擎对撞、9 错解各 14 例拒。JSON `finiten/r2428_rigid_power_sums.json`。
- `r2428/hvector_sign.py` — 伪森林单纯复形的 $h$-向量符号普查：52 实例 38 例含负分量、变号次数可达 3、ULC 51/52 但含负时平凡。JSON `finiten/r2428_hvector_sign.json`。
- `r2428/carrier_roles.py` — 双侧载体角色精确判定：54 精确有理点上 $\Sigma_n-\mathcal L_n-\mathcal U_n=\frac1n\log N_K$ 残差 $\le10^{-60}$，$\lambda=10^{19}$ 上 $\mathcal L_n\equiv0$、义务全在 $\mathcal U_n$。JSON `finiten/r2428_carrier_roles.json`。
- 口径禁令（R2428-A，§11.6）：恒等式属二项反演投影、不提供独立杠杆；$h$-向量非负性与单负块两条路线已否证；GAP-11 义务定位已修正为 $\mathcal U_n$ 饱和；空腔 $\beta^\ast$ 不入链；未证 $(U)$／$(L)$／P1a。
"""
if "R2428-A 脚本" not in idx:
    idx = idx.rstrip("\n") + "\n" + IDX_ADD.lstrip("\n")
    with io.open(IDX, "w", encoding="utf-8", newline="\n") as f:
        f.write(idx)

print("lines", l0, "->", l1, "bytes", b0, "->", b1, delta)
print("pipes", raw.count("|"), "dollars", raw.count("$"), "backup", BACKUP)
