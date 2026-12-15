# -*- coding: utf-8 -*-
import hashlib
import shutil
from pathlib import Path

ROOT = Path(r"d:\Users\15272\Desktop\AI4MATH")
DOC = ROOT / "随机图去环数.md"
BACK = ROOT / "logs" / "backups" / "随机图去环数.md_pre-r2466_20261206"

raw = DOC.read_bytes()
text = raw.decode("utf-8")
assert not raw.startswith(b"\xef\xbb\xbf") and b"\r" not in raw and b"\t" not in raw
base_lines = len(text.splitlines())
base_bytes = len(raw)
if not BACK.exists():
    shutil.copy2(DOC, BACK)
braw = BACK.read_bytes()
assert hashlib.sha256(braw).digest() == hashlib.sha256(raw).digest()

R_TEMPLATE = r"""[R2466-A]
object=最大伪森林 Hamming 刚性的熵阈值放宽、交错区 $S$–$T$ 分隔恒等式、见证 packing 反例与简单环 packing 候选；状态 PROVED;COMPUTATIONALLY_VERIFIED;GAP。
domain=一切有限简单图；$B,B'$ 为最小伪森林删集，$A=V\setminus B$、$A'=V\setminus B'$ 为最大伪森林，$d=\vert B\setminus B'\vert=\vert B'\setminus B\vert$；$\beta$ 为两两顶点不交的非伪森林极小见证最大数，$\nu_{\rm cyc}$ 为两两顶点不交简单环最大数。
exact=(i) 熵阈值严格放宽（PROVED）：固定一对最大集，$N_K\le\binom Kd\binom{n-K}d\le(en/d)^{2d}$，故 $\log N_K\le2d\log(en/d)$；只要 $d=o(n)$ 即有 $\log N_K=o(n)$，不再需要 R2240-A 的 $d=o(n/\log n)$。机制是 $x\log(e/x)\to0$（$x\downarrow0$），不是额外对数松弛。
  exact+=(ii) 交错区分隔恒等式（PROVED）：令 $H=G-(B\cap B')$、$C=V\setminus(B\cup B')$、$S=B\setminus B'$、$T=B'\setminus B$；则 $H-S=C\cup T$ 与 $H-T=C\cup S$ 都是伪森林。若 $Z\subseteq V(H)$ 击中全部 $S$–$T$ 路，则 $H-Z$ 的每个连通分量至多接触 $S,T$ 之一，因而落入上述一个伪森林侧，$H-Z$ 为伪森林；由 $E_0$ 最小性得 $\vert Z\vert\ge d$。Menger 给 $S$–$T$ 顶点分隔数恰为 $d$，并给 $d$ 条两两顶点不交的 $S$–$T$ 路。
  exact+=(iii) packing 反例（PROVED，显式见证）：$n=8$，边为 $(0,1),(0,4),(0,5),(0,6),(0,7),(1,2),(1,3),(1,4),(1,7),(2,4),(2,5),(2,6),(2,7),(3,4),(3,5),(3,6),(3,7),(4,6),(4,7),(6,7)$；$S_0=\{0,1,2,3\}$、$T_0=\{4,5,6,7\}$ 都是 $4$ 点最大伪森林，$E_0=4$、$d=4$；全部 $36$ 个极小非伪森林见证两两相交，$\beta=1$，而 $\nu_{\rm cyc}=2$（两个不交三角形 $0,1,4$ 与 $2,6,7$）。故一般图上 $d\le3\beta$、$d\le2\beta+1$ 均假；这不排除 $d\le C\nu_{\rm cyc}+C'$。
  exact+=(iv) 有限证据（COMPUTATIONALLY_VERIFIED）：$575$ 个精确图上 $d\le\nu_{\rm cyc}+2$ 零违例、最大 $d-\nu_{\rm cyc}=2$；另一组 $1850$ 图、$60146$ 个最优删集对上，$d\le2\beta_H+1$ 零违例（$\beta_H$ 限定在 $H$ 内），但 (iii) 的图不在该抽样中且已推翻其全称读法。抽象超图另有独立复核的 $d=4,\tau=4,\nu=1$ 候选，只说明一般横贯命题假，不是图实现证据。
residual=标准 Erdős–Pósa 给森林反馈顶点集 $Z$ 的大小 $O(\nu_{\rm cyc}\log\nu_{\rm cyc})$，而 $H-Z$ 为森林即伪森林，故只能推出 $d\le O(\nu_{\rm cyc}\log\nu_{\rm cyc})=O(n)$；这对 (i) 不足。$\beta\le\nu_{\rm cyc}$，故 $d=O(\beta\log\beta)$ 也不足；需要线性覆盖、$d=o(n)$ 的直接结构定理，或 $f(k)=o(k\log k)$ 加 ER 额外输入。(iii) 是 $n=8,m=20$ 的稠密图，不在 ER 稀疏典型域，不说明 $(L)$ 为假。
gate=research/r2466/key_gates.py；decycling_results/finiten/r2466_delta_packing_witness.json；独立 DSU 与逐分量边数两引擎；$E_0=4$、小于 $4$ 的删集 $0$、$36$ 见证、不交见证对 $0$、$4$ 条不交 $S$–$T$ 边；辅助扫描日志 logs/r2466_beta_packing.log、r2466_true_cycle_large.log、r2466_per_pair_beta.log、r2466_critical_d4_verified.log。
relation=R2240-A 的充分条件由 $o(n/\log n)$  sharpen 为 $o(n)$；R2307-A 自行车穿跨引理改写为精确 $S$–$T$ 分隔形式；R2434-A 的 $\delta_{\rm H}$ 入口仍 OPEN，$\mathcal K$、$(U)$、$(L)$、P1a 均未证。
gate+=差分=__DIFF__
"""

start = text.index("[S0.0] 当前前线")
end = text.index("[S0.1]", start)
NEW_STATUS = r"""[S0.0] 当前前线
object=最新 R = R2466-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 CONDITIONAL。
object=主靶：$\delta_{\rm H}=o(n)$ 的结构证明（R2466-A(i) 已把原 $o(n/\log n)$ 条件放宽）与桶级 $\tau_\alpha\ge0$ 并行；$(U)$ 侧仍为 GAP-4／GAP-2。
object=R2466-A：交错区 $S$–$T$ 分隔数恰为 $d$；$d=4,\beta=1,\nu_{\rm cyc}=2$ 的显式图反例排除 $d\le3\beta$ 与 $d\le2\beta+1$；$d\le\nu_{\rm cyc}+2$ 在 575 图零违例但未证。
object=已证／已否：球覆盖熵阈值 $d=o(n)$；Menger 分隔恒等式；R2465-A 串约化展开与 theta 闭式；R2464-A 纯移动 no-go；R2455-A Petersen 否证。
object=下一动作：① 证 $d\le C\nu_{\rm cyc}+C'$ 或在稀疏大图中找 $d-\nu_{\rm cyc}$ 增长的反例；② 若只有 $O(\nu\log\nu)$，寻找 ER 上额外 $o(\log n)$ 或直接 $d=o(n)$；③ 串约化核 $\tau_\beta\ge0$；④ GAP-4／GAP-2。
object=禁止再用桶级纯移动单射、后缀映射加第二纯移动规则、FG／BG／EX／LERW／firstW／字典序简单路；禁止把 $\beta$ 与 $\nu_{\rm cyc}$ 混用，禁止把标准 EP 的 $O(\nu\log\nu)$ 当作 $o(n)$。
object=文档统计：__STATS__

"""

queue_prefix = "exact=队首（R2465-A 后）："
qstart = text.index(queue_prefix)
qend = text.index("\n", qstart)
new_queue = (r"exact=队首（R2466-A 后）：① 最大伪森林对称差的简单环 packing 界 $d\le C\nu_{\rm cyc}+C'$"
             "——先证或在稀疏大图中否证 $d=O(\\nu_{\\rm cyc})$；标准 EP 的 $O(\\nu\\log\\nu)$ 只给 $O(n)$，不足以走 R2466-A(i)；"
             "② 若线性界失败，改证 ER-whp $d=o(n)$，不得把一般图反例外推为 $(L)$ 失败；"
             "③ 串约化核上的 $\\tau_\\beta\\ge0$ 与骨架表族闭合；④ $\\Delta_{\\rm top}(7)$；⑤ GAP-4／GAP-2。"
             "禁止桶级纯移动单射及 R2464-A 已列七族规则。")

text = text[:start] + NEW_STATUS + text[end:]
# Recompute queue position after status replacement.
qstart = text.index(queue_prefix)
qend = text.index("\n", qstart)
text = text[:qstart] + new_queue + text[qend:]
anchor = "[S2.5] 三枚障碍与同源核"
assert text.count(anchor) == 1
text = text.replace(anchor, R_TEMPLATE + anchor, 1)

diff = "(Δ行 +0, ΔB +0)"
for _ in range(12):
    lines_now = len(text.replace("__STATS__", "0 行、0 B").splitlines())
    # stats computed from the prospective final text; iterate byte digits below.
    candidate = text.replace("__DIFF__", diff)
    # Replace stats token with a temporary fixed marker, then solve numeric fixed point.
    stats = f"{len(candidate.splitlines())} 行、{len(candidate.encode('utf-8'))} B"
    candidate = candidate.replace("__STATS__", stats)
    # If stats was already substituted from prior iteration, normalize via regex not needed:
    # reconstruct from base each iteration is simpler and deterministic below.
    new_diff = f"(Δ行 {len(candidate.splitlines()) - base_lines:+d}, ΔB {len(candidate.encode('utf-8')) - base_bytes:+d})"
    if new_diff == diff:
        break
    diff = new_diff
    # Rebuild text from original raw for next iteration.
    text = raw.decode("utf-8")
    s0 = text.index("[S0.0] 当前前线")
    e0 = text.index("[S0.1]", s0)
    status = NEW_STATUS.replace("__STATS__", stats)
    text = text[:s0] + status + text[e0:]
    qs = text.index(queue_prefix)
    qe = text.index("\n", qs)
    text = text[:qs] + new_queue + text[qe:]
    text = text.replace(anchor, R_TEMPLATE, 1) if False else text
    # Insert R with current diff placeholder retained.
    text = text.replace(anchor, R_TEMPLATE, 1)
    # R_TEMPLATE still has __DIFF__; next loop replaces it in candidate only, not text.
    # Ensure next base reconstruction inserts it anew.

# The loop above mutates text to a version with stats substituted and R placeholder intact.
# Produce final directly from a fresh reconstruction to avoid stale tokens.
final = None
diff = "(Δ行 +0, ΔB +0)"
for _ in range(20):
    base = raw.decode("utf-8")
    s0 = base.index("[S0.0] 当前前线")
    e0 = base.index("[S0.1]", s0)
    # Use a tentative stats string; line count is independent of its content.
    tentative_stats = "0 行、0 B"
    status = NEW_STATUS.replace("__STATS__", tentative_stats)
    base = base[:s0] + status + base[e0:]
    qs = base.index(queue_prefix)
    qe = base.index("\n", qs)
    base = base[:qs] + new_queue + base[qe:]
    base = base.replace(anchor, R_TEMPLATE, 1)
    cand = base.replace("__DIFF__", diff)
    nlines = len(cand.splitlines())
    nbytes = len(cand.encode("utf-8"))
    stats = f"{nlines} 行、{nbytes} B"
    cand = cand.replace("__STATS__", stats)
    nbytes2 = len(cand.encode("utf-8"))
    if nbytes2 != nbytes:
        stats = f"{nlines} 行、{nbytes2} B"
        cand = cand.replace(f"{nlines} 行、{nbytes} B", stats)
        nbytes2 = len(cand.encode("utf-8"))
    new_diff = f"(Δ行 {nlines - base_lines:+d}, ΔB {nbytes2 - base_bytes:+d})"
    final = cand
    if new_diff == diff:
        break
    diff = new_diff

assert final is not None and "__DIFF__" not in final and "__STATS__" not in final
assert "|" not in final and "\r" not in final and "\t" not in final
assert all(line.count("$") % 2 == 0 for line in final.splitlines())
assert all(len(line.encode("utf-8")) <= 1600 for line in final.splitlines())
assert len(final.splitlines()) - base_lines <= 40 + 20
DOC.write_bytes(final.encode("utf-8"))
print("R2466", diff, "lines", base_lines, "->", len(final.splitlines()),
      "bytes", base_bytes, "->", len(final.encode("utf-8")),
      "sha", hashlib.sha256(final.encode("utf-8")).hexdigest()[:16])
