# -*- coding: utf-8 -*-
"""Apply R2317-A to the authority document (atomic, with delta report)."""
import io, os, shutil, time

P = r'D:\Users\15272\Desktop\AI4MATH\随机图去环数.md'
B = r'D:\Users\15272\Desktop\AI4MATH\logs\backups\decycling_before_r2317_' + time.strftime('%Y%m%d_%H%M%S') + '.md'
shutil.copy2(P, B)
with io.open(P, 'r', encoding='utf-8', newline='') as f:
    s = f.read()
old_len = len(s.encode('utf-8')); old_lines = s.count('\n')

block = r'''**R2317-A（$Q_3$ 全度深度 $1$ 闭合、$K_6$ 顶层深度 $2$ 与 $120$ 的 Dulmage--Mendelsohn 见证；COMPUTATIONALLY_VERIFIED-精确证书加 no-go 修正）**：探针头：$\mathcal G=T_{\rm c}\succeq_{\rm coeff}0$（均匀 $t$、单图、内点），对象 = 度级二分图的完整初等移动族，量词 = 每图每度，定义域 = $Q_3$ 与 $K_6$，状态 `COMPUTATIONALLY_VERIFIED`；$\mathcal P_1$ = 饱和顶层（$m=2n-4$）是否需深度 $2$；$\mathcal P_2$ = 深度 $2$ 缺口的真实载体。
**R2317-A(i)（$Q_3$ 全度深度 $1$ 闭合；精确）**：$Q_3$（$n=8$、十二边、三终端 $0,1,2$）森林 $2\,656$，坏对 $1\,168\,640$、正对 $1\,285\,956$；度 $0$--$12$ 的坏对依次 $1,22,230,1\,518,7\,074,24\,620,65\,890,137\,254,222\,049,273\,826,246\,196,146\,184,43\,776$，完整初等族的逐度最大匹配 unmatched 全 $0$，无需深度 $2$。顶层 $m=12$ 的坏侧为 $|R|=5$（三连通分量、每终端一个）与 $|B|=7$（生成树），正对 $50\,176$ 对坏对 $43\,776$ 仅余 $6\,400$，仍由深度 $1$ 闭合。
**R2317-A(ii)（$K_6$ 九度闭合与顶层深度 $2$；精确）**：$K_6$（$m=15$）坏对 $521\,896$、正对 $675\,684$；度 $0$--$7$ 深度 $1$ 闭合；度 $8$（顶层，$|R|=3$、$|B|=5$，正对 $186\,624=432^2$、坏对 $139\,968=108\cdot1\,296$）深度 $1$ 的 unmatched 为 $120$，经两步入边后归 $0$。故 $K_5$ 度 $6$ 与 $K_6$ 度 $8$ 的深度 $2$ 需求同为饱和顶层现象，而 $Q_3$ 的饱和顶层不需要深度 $2$。
**R2317-A(iii)（$120$ 的 Hall 紧集结构；精确加 no-go）**：$K_6$ 度 $8$ 的 Dulmage--Mendelsohn 紧集有 $1\,752$ 个坏对、邻域 $1\,632$，缺陷恰 $120$；轨道普查以 $R$ 分量为 $\{0,3,4,5\},\{1\},\{2\}$ 者为主（$u$ 的分量为四顶点、$v,w$ 为单点），$B$ 度序列 $(1,1,1,2,2,3)$ 有 $360$ 个、$(1,1,1,1,2,4)$ 有 $240$ 个；紧集内每点像数 $1$--$15$，即缺口不是单点无像而是全局匹配容量。故 R2316-A(ii) 把 $K_5$ 的深度 $2$ 读作「四圈加三角形紧配置」的局部效应不成立：$K_6$ 的紧集由星状 $R$ 与低度 $B$ 承载，该局部构型不是判别量；正确候选形态是「完全图饱和顶层的匹配容量效应」，状态 `OPEN`。
**R2317-A(iv)（方法勘误：受限移动图的匹配不能判 Hall；PROVED-反例）**：只对当前 unmatched 点补全移动、其余点仅留主移动时，$Q_3$ 的度 $3,10,11,12$ 给出伪 unmatched $1,11,54,17$；把完整初等族给每个坏对后同四度全为 $0$。故「受限图的完美匹配失败」不构成 Hall 阻碍证据；任何 Hall 结论必须在每点带完整移动表的图上取。R2315-A(iv) 与 R2316-A(iii) 的边界由此补强，禁止把引擎限制读成数学阻碍。
**R2317-A(v)（门与关系）**：门：`research/r2313/q3k6_full.py`（完整族逐度匹配；JSON `q3k6_full_q3.json`、`q3k6_full_k6.json`），`research/r2313/k6_top_probe.py`（顶层 $120$ 点与轨道普查），`research/r2313/k6_dm_witness.py`（紧集 $1\,752/1\,632$）；早期 `q3k6_cert.py` 的读数因受限匹配作废并保留为 (iv) 的见证。关系：补上 R2315-A(iv) 的 $Q_3/K_6$ 门，收窄 R2316-A(ii) 的紧配置读法；不改变 R2314-A 八图与 R2316-A $W_5$ 的证书，不构成 $\mathcal K$ 的证明。
(Δ行 +10, ΔB PLACEHOLDER)
'''

anchor = '(Δ行 +6, ΔB +2459)\n'
assert s.count(anchor) == 1
s = s.replace(anchor, anchor + block)

# ---- status block ----
i0 = s.index('### 0.0')
i1 = s.index('### 0.1', i0)
seg = s[i0:i1]
start = seg.index('最新 R = R2316-A')
end = seg.index('文档统计：')
end2 = seg.index('\n', end)
new_status = (
 '最新 R = R2317-A：**$Q_3$ 全度深度 $1$ 闭合；$K_6$ 顶层度 $8$ 的深度 $1$ 缺 $120$ 由深度 $2$ 归零**。'
 '$Q_3$ 坏对 $1\,168\,640$、度 $0$--$12$ unmatched 全 $0$；$K_6$ 坏对 $521\,896$、度 $0$--$7$ 深度 $1$，'
 '度 $8$（$|R|=3$、$|B|=5$）深度 $1$ 余 $120$、深度 $2$ 归 $0$。$120$ 的 Hall 紧集 $1\,752$ 对邻域 $1\,632$，'
 '其载体是星状 $R$ 与低度 $B$，故 R2316-A(ii) 的「$K_5$ 型四圈加三角形」局部读法撤回，改判为饱和顶层匹配容量（`OPEN`）。'
 '受限移动图的匹配被证明会给出伪阻碍（$Q_3$ 度 $3,10,11,12$：$1,11,54,17\to0$）。P1a 未达成；$(U)$ 未动。\n\n'
 '结论：逐度证书覆盖十二具名图（十图加 $Q_3,K_6$）；深度 $2$ 需求仅见于 $K_5$ 度 $6$ 与 $K_6$ 度 $8$ 两处饱和顶层，'
 '$Q_3$ 的同型顶层深度 $1$ 闭合。$\mathcal K$ 仍无一般证明。\n\n'
 '下一步（唯一）：① 饱和顶层（$m=2n-4$，$R$ 三分量各含一终端、$B$ 生成树）的一般注入与 DM 紧集的轨道缺陷公式；'
 '② 若①两轮无纸面推进，转 R2312-A(iv) 的 $\partial\'$ 与紧化边界成对；③ 低优先：$(U)$ 的 F24 余项定号、'
 '深度 $2$ 证书用于 ER 2-核 3-连通核、Cao 条件化 $\theta$、$\bar\pi$ 与 $\mathcal D$。\n\n'
 '文档统计：唯一权威 `随机图去环数.md`；每轮按 §0.5 追加。禁止整篇重写、禁清单与字节差分写入 R 块末；`doc_guard.py` 与指纹四查。'
)
seg2 = seg[:start] + new_status + seg[end2:]
s = s[:i0] + seg2 + s[i1:]

# ---- queue ----
q_old = s[s.index('当前队首（2026-11-06，R2316-A 后）'):]
q_line_end = q_old.index('\n')
q_line = q_old[:q_line_end]
q_new = ('当前队首（2026-11-06，R2317-A 后）：① 饱和顶层（$m=2n-4$，$R$ 三分量、$B$ 生成树）的一般注入与 DM 紧集的轨道缺陷公式；'
 '② 若①两轮无纸面推进，转 R2312-A(iv) 的 $\\partial\'$ 与紧化边界成对；③ 低优先：$(U)$ 的 F24 余项定号、'
 '深度 $2$ 证书用于 ER 2-核 3-连通核、Cao 条件化 $\\theta$、$\\bar\\pi$ 与 $\\mathcal D$。'
 '两项两轮无实质推进则回到 $(L)$ 的层熵律。历史分层路线保留如下，不再作为主攻。')
s = s.replace(q_line, q_new, 1)

# ---- 11.2 correction line ----
i2 = s.index('### 11.3')
line112 = '勘误（R2317-A）：R2316-A(ii) 的「$K_5$ 型紧配置引理（四圈加三角形）」读法撤回——$K_6$ 度 $8$ 的 $120$ 缺陷紧集由星状 $R$ 与低度 $B$ 承载，$Q_3$ 的饱和顶层深度 $1$ 闭合；正确候选为饱和顶层的匹配容量效应。\n\n'
s = s[:i2] + line112 + s[i2:]

# ---- 11.6 review ----
i3 = s.index('R2316 弧审稿结论')
i4 = s.index('\n', i3)
review = ('\nR2317 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：$Q_3$ 全度、$K_6$ 九度的完整族逐度证书，以及 $120$ 的 DM 紧集结构，'
 '属证据与瓶颈刻画级增量，不含 P1a 定理，期刊档次不变（二区）。硬伤：① 两图不是一般定理，十二图清单不等于穷举；'
 '② 深度 $2$ 需求只在 $K_5$ 度 $6$ 与 $K_6$ 度 $8$ 各一例，且 $Q_3$ 同型顶层不需深度 $2$，「完全图饱和顶层」仍是候选；'
 '③ 匹配由 scipy 求得，证书须脚本复跑逐边复核；④ $K_6$ 顶层 $432^2$ 与 $108\cdot1\,296$ 只是 Cayley 型计数恒等式，不构成本身证明；'
 '⑤ 受限匹配伪阻碍已在 (iv) 记录，禁止再用两阶段引擎出 Hall 结论。升档路径：① 给饱和顶层的一般注入引理（三分量 $R$ 与生成树 $B$ 的配对）；'
 '② 把 DM 紧集结构化为 $S_n$ 轨道并证缺陷公式；③ 推广到 ER 2-核 3-连通核。改进以通过审查为准，不以「与证书一致」为准。')
s = s[:i4] + review + s[i4:]

# ---- write atomically ----
tmp = P + '.tmp'
with io.open(tmp, 'w', encoding='utf-8', newline='\n') as f:
    f.write(s)
os.replace(tmp, P)
new_len = len(s.encode('utf-8')); new_lines = s.count('\n')
# delta placeholders
dl = new_lines - old_lines; db = new_len - old_len
s = s.replace('(Δ行 +10, ΔB PLACEHOLDER)', '(Δ行 +%d, ΔB +%d)' % (dl, db))
with io.open(P, 'w', encoding='utf-8', newline='\n') as f:
    f.write(s)
print('OLD', old_lines, old_len, 'NEW', s.count('\n'), len(s.encode('utf-8')))
print('delta', s.count('\n')-old_lines, len(s.encode('utf-8'))-old_len)
print('pipes', s.count('|'), 'dollars', s.count('$'), 'backup', B)
