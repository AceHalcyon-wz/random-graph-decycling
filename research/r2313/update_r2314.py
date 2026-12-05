# -*- coding: utf-8 -*-
"""Atomic update: append R2314-A, refresh §0.0, §10.2, §10.5, §11.6."""
import io, os, shutil, re

P = r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BAK = r'D:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_pre_R2314.md'
with io.open(P, 'r', encoding='utf-8', newline='') as f:
    s = f.read()
old_b = len(s.encode('utf-8')); old_l = s.count('\n') + 1
lines = s.split('\n'); assert lines[-1] == ''

def find_unique(prefix):
    idx = [i for i, ln in enumerate(lines) if ln.startswith(prefix)]
    assert len(idx) == 1, (prefix, idx)
    return idx[0]

new_status = (r"最新 R = R2314-A。**度级注入证书机器与首个精确 Hall 阻碍**：R2314-A 把 R2313-A 的度级注入实现为可独立复核的二分匹配证书（左为坏行 ${\rm cl}R=n$，右为正锥 $A\times B$；边为恒等、转置、沿终端路的单边与 $\le3$ 边搬移、整臂搬移、同侧替换、$R\leftrightarrow B$ 交换、跨侧替换与 $\le2$ 边跨替换，全部保总度与两侧森林性）。$K_4,C_5,C_6,W_4,K_{3,3}$、三棱柱、$P_4,\theta_{222}$ 上逐度完美匹配（$K_{3,3}$ 坏对 $20\,992$、三棱柱 $11\,932$、$K_5$ 坏对 $6\,693$）；三棱柱必须把 $R\cup B$ 外的新边换入（$\mu$-混合）才闭合。$K_5$ 度 $6$ 在全部上述移动下仍余 $4$ 个坏对无像（显式四对见正文），是首个精确 Hall 阻碍。P1a 未达成，$(U)$ 未动。")

new_net = (r"净结论：$\mathcal K$ 的逐度验证已从数值门升级为**匹配证书**：$8$ 个图（含 $K_{3,3}$ 与三棱柱两个 3-连通非 SP 图）有显式逐度注入；$K_5$ 度 $6$ 的 $4$ 个无像对说明固定局部族不完备，必须允许全局匹配或宽度随 $n$ 增长。匹配只覆盖所列图，不构成 $\mathcal K$ 的证明。P1a 未达成，$(U)$ 未动。")

new_next = (r"下一动作（唯一化，R2314-A）：① 对 $K_5$ 度 $6$ 的 $4$ 个 Hall 点给显式全局匹配，或证明其邻域必须含无界跨臂搬移；② 把证书机器用于 ER 2-核的 3-连通核（$n\le9$ 精确森林枚举）与 $K_6/W_5$ 度窗；③ 把匹配证书与 R2313-A 的缺陷账本统一为 $\mathrm{def}=\mathrm{slack}$ 的证书化；④ 低优先 $(U)$ 的 F24 余项定号。")

rblock = [
r"**R2314-A（度级注入的匹配证书：八图闭合与 $K_5$ 度 $6$ 的首个 Hall 阻碍；COMPUTATIONALLY_VERIFIED-精确证书）**：探针头：$\mathcal G=T_{\rm c}\succeq_{\rm coeff}0$（均匀 $t$、单图、内点），对象 = 度级二分图，量词 = 每图每度 $m$，定义域 = 所列图与所列移动族，状态 `COMPUTATIONALLY_VERIFIED`。$\mathcal P_1$ = 把 R2313-A 的 degrees 注入实现为可复核匹配；$\mathcal P_2$ = 定位其不完备点。",
r"**R2314-A(i)（证书定义；PROVED-构造）**：固定（多重）图 $H$、三终端与总度 $m$。左点 = 坏对 $\{(R,B):{\rm cl}R=n,\ \vert R\vert+\vert B\vert=m\}$，右点 = 正对 $\{(R,B):{\rm cl}R\in A,\ {\rm cl}B\in B,\ \vert R\vert+\vert B\vert=m\}$，$A=\{n,b,c\}$、$B=\{n,a,c\}$。边集为移动族 $\mathcal M$：恒等；转置；沿 $B$ 的三条终端路的单边 $B\to R$ 横穿搬移；$B\setminus R$ 的 $\le3$ 条边的整体搬移；$B$-Steiner 中位点到各终端的整臂搬移（要求 $R$-横穿）；把一个边换成 $R\cup B$ 外新边的同侧替换；$R\leftrightarrow B$ 单边交换；删一侧一边并在他侧加一外边的跨侧替换；以及 $\le2$ 边的跨侧替换。每个移动都保 $\vert R\vert+\vert B\vert=m$、保两侧森林性，且只连向已核验为正的对。左点全被匹配覆盖即给出逐度单射，从而给出 $T_m(H)\ge0$ 的组合证书。",
r"**R2314-A(ii)（八图逐度闭合；精确匹配）**：逐度完美匹配（左点数与右点数、边数、脚本 `research/r2313/matching_cert.py`，JSON `research/r2313/matching_cert_summary.json`）：$K_4$ $152/196/248$、$C_5$ $217/225/401$、$C_6$ $945/961/2\,118$、$W_4$ $1\,876/2\,496/3\,867$、$K_{3,3}$ $20\,992/25\,600/67\,285$、三棱柱 $11\,932/15\,376/407\,984$、$P_4$ $24/28/37$、$\theta_{222}$ $1\,458/1\,458/2\,994$；逐度 unmatched 全 $0$。$K_{3,3}$ 与三棱柱是 3-连通、含 $K_4$ minor 的图；故这两图上的 $\mathcal K$ 有独立于闭式与数值扫描的显式逐度注入。",
r"**R2314-A(iii)（$\mu$-混合的必要性：三棱柱）**：若只用保 $\mu=R\cup B$ 的移动（恒等、转置、单边/多边搬移、整臂、$R\leftrightarrow B$ 交换），三棱柱在度 $7,8$ 各余 $2$ 个坏对；把 $H\setminus(R\cup B)$ 的新边换入（同侧替换）后 unmatched 归 $0$。故「桶级 Hall 失败」与「度级注入」之间的差别是真实的：度级允许改变 $\mu$，三棱柱的证书必须用这一自由度。",
r"**R2314-A(iv)（$K_5$ 度 $6$ 的 Hall 阻碍；精确）**：$K_5$ 的全部坏对 $6\,693$ 个，度 $0$–$5$ 全过；度 $6$ 的坏对 $1\,875$ 个，在 $\mathcal M$ 的全部移动（含 $\le3$ 边搬移与 $\le2$ 边跨替换）后仍有 $4$ 个无像：$R=\{04,34\}$ 与 $B=\{01,13,23,24\}$；$R=\{04,34\}$ 与 $B=\{02,13,23,24\}$；$R=\{23,34\}$ 与 $B=\{01,13,14,24\}$；$R=\{23,34\}$ 与 $B=\{02,13,14,24\}$。四个 $R$ 都是类 $n$ 的二边路、$B$ 都是类 $e$ 的四边树；其对称差 $2$ 的近邻正对在匹配中均已被占用或需跨侧双替换之外的结构。$K_5$ 的 $T_{\rm c}$ 由 R1765-B 的闭式 $t(625t^5+775t^4+419t^3+119t^2+17t+1)$ 全正，故这是证书族的 Hall 阻碍，不是不等式反例。",
r"**R2314-A(v)（与旧结论关系与边界）**：把 R2137-C 的桶级不足升级为度级的精确定位：在 $\mu$-混合被允许后，八图闭合而 $K_5$ 度 $6$ 给出首个阻碍，说明任何「固定宽度局部规则」都不足以给出一般注入，正解必须含全局匹配或宽度随 $n$ 增长的搬移。门为精确整数枚举加 scipy 最大二分匹配；匹配证书可由脚本复跑逐边复核，JSON 落盘汇总与四个无像对。诚实项：只覆盖所列图与所列移动族；未给 $K_5$ 度 $6$ 的全局匹配，也未证明其不存在；不构成 $\mathcal K$ 的证明。",
]

kill_line = (r"补充判死（R2314-A）：禁止把本轮的局部移动族（恒等/转置/$\le3$ 边搬移/整臂/同侧替换/$R\leftrightarrow B$ 交换/跨侧替换/$\le2$ 边跨替换）当作度级注入的完备族（$K_5$ 度 $6$ 余 $4$ 个坏对，JSON 已落盘）；禁止把匹配证书读作 $T_{\rm c}\succeq0$ 的一般证明（只覆盖所列图）；禁止把 $K_5$ 的 Hall 阻碍读作 $T_{\rm c}$ 为假（R1765-B 闭式全正）。")

queue_line = (r"当前队首（2026-11-06，R2314-A 后）：① $K_5$ 度 $6$ 的 $4$ 个 Hall 点：给显式全局匹配，或证其邻域必含无界跨臂搬移；② 把匹配证书用于 ER 2-核的 3-连通核（$n\le9$ 精确森林枚举）与 $K_6/W_5$ 度窗；③ 把匹配证书与 R2313-A 的缺陷账本（$\mathrm{def}\le\mathrm{slack}$）统一；④ 保留 R2312-A 的 $\partial'$ 与 R2313-A 的 last-crossing 度为并行；⑤ 低优先 $(U)$ 的 F24 余项定号。两项两轮无实质推进则回到 $(L)$ 的层熵律。历史分层路线保留如下，不再作为主攻。")

review_line = (r"R2314 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：把度级注入实现为可复核的匹配证书，在 $8$ 个图（含 $K_{3,3}$、三棱柱）上逐度闭合，并在 $K_5$ 度 $6$ 给出首个精确 Hall 阻碍，属证据与瓶颈刻画级增量，不含 P1a 定理，期刊档次不变（二区）。硬伤清单：① 匹配只在所列图与所列移动族上成立，不得外推为一般定理；② $K_5$ 的 $4$ 个无像对是相对该族的 Hall 阻碍，不是对任意注入的否证，更不是 $T_{\rm c}$ 的反例（$K_5$ 有 R1765-B 全正闭式）；③ 三棱柱的闭合依赖把 $\mu$ 外新边换入，故「桶级不足」的准确表述是「$\mu$-保持族不足，$\mu$-混合族在该图必要」；④ 计数为精确整数，匹配由 scipy 求得，证书须以脚本复跑并逐边独立复核（JSON 只存汇总与四个无像对）；⑤ 不得把八图闭合写成 $n\le9$ 穷举。升档路径：① $K_5$ 度 $6$ 的全局匹配或宽度无界证明；② 把证书机器推广到 ER 2-核 3-连通核；③ 给匹配族的完备性判据。改进以通过审查为准。")

i9 = find_unique('最新 R = R2313-A。'); lines[i9] = new_status
i11 = find_unique('净结论：'); lines[i11] = new_net
i13 = find_unique('下一动作（唯一化，R2313-A）：'); lines[i13] = new_next

i_delta = find_unique('(Δ行 +10, ΔB +6317)')
lines[i_delta+1:i_delta+1] = rblock
i_last = i_delta + len(rblock)
lines.insert(i_last+1, '(Δ行 +0, ΔB +0)')  # placeholder

i_kill = find_unique('补充判死（R2313-A）：'); lines.insert(i_kill+1, kill_line)
i_q = find_unique('当前队首（2026-11-06，R2313-A 后）：'); lines[i_q] = queue_line
i_rev = find_unique('R2313 弧审稿结论（顶刊审稿人对抗审查，增量）。'); lines.insert(i_rev+1, review_line)

new_s = '\n'.join(lines)
new_l = new_s.count('\n') + 1
# compute delta excluding the placeholder line itself, then set it
base = new_s.replace('(Δ行 +0, ΔB +0)', '')
# We need the delta measured on the final text; the delta line length affects bytes.
# Iterate to a fixed point.
rec = '+0, ΔB +0'
for _ in range(5):
    trial = new_s.replace('(Δ行 +0, ΔB +0)', '(Δ行 +%d, ΔB +%d)' % (new_l - old_l, 0))
    nb = len(trial.encode('utf-8'))
    rec_new = '(Δ行 +%d, ΔB +%d)' % (new_l - old_l, nb - old_b)
    if trial.count('(Δ行 +%d, ΔB +%d)' % (new_l - old_l, nb - old_b)) == 1:
        break
# simpler: directly format with the final byte count
dl = new_l - old_l
dummy = new_s.replace('(Δ行 +0, ΔB +0)', '(Δ行 +%d, ΔB +%d)' % (dl, 0))
extra = len(dummy.encode('utf-8')) - old_b
final = new_s.replace('(Δ行 +0, ΔB +0)', '(Δ行 +%d, ΔB +%d)' % (dl, extra))
# verify
nb = len(final.encode('utf-8'))
dltxt = '(Δ行 +%d, ΔB +%d)' % (dl, extra)
assert final.count(dltxt) == 1
assert final.count('$') % 2 == 0 and '|' not in final and '\t' not in final and '\r' not in final

os.makedirs(os.path.dirname(BAK), exist_ok=True)
shutil.copy2(P, BAK)
tmp = P + '.tmp'
with io.open(tmp, 'w', encoding='utf-8', newline='') as f:
    f.write(final)
os.replace(tmp, P)
print('OLD', old_l, old_b, 'NEW', final.count('\n')+1, nb)
print('delta line', dltxt)
