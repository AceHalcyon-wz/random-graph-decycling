# -*- coding: utf-8 -*-
import io, os, shutil
P=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BAK=r'D:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_pre_R2315.md'
s=io.open(P,'r',encoding='utf-8',newline='').read()
old_b=len(s.encode('utf-8')); old_l=s.count('\n')+1
lines=s.split('\n'); assert lines[-1]==''
def fu(pref):
    idx=[i for i,ln in enumerate(lines) if ln.startswith(pref)]
    assert len(idx)==1,(pref,idx); return idx[0]

new_status=(r"最新 R = R2315-A。**K5 度 $6$ 的深度 1 Hall 阻碍由深度 2 复合移动修复**：R2314-A(iv) 的 $4$ 个无像点在初等移动图的两步闭包下分别可达 $77/46/110/76$ 个森林对，新增正边 $305$ 条；重跑最大匹配后 unmatched $0$。故九个具名图（$K_4,C_5,C_6,W_4,K_{3,3}$、三棱柱、$P_4,\theta_{222},K_5$）全部有逐度匹配证书，仅 $K_5$ 的四个像需 $2$ 步。新靶：**深度 $2$ 充分性**（固定半径局部匹配定理）。P1a 未达成，$(U)$ 未动。")
new_net=(r"净结论：度级证书机器在九图上闭合；$K_5$ 的深度 $1$ Hall 阻碍被证明是深度 $2$ 效应，$\mathcal K$ 的证书义务可改写为固定半径 $2$ 的局部匹配。九图之外未测（$K_6/W_5/Q_3$ 的全森林对枚举超预算），深度 $2$ 的一般性未证。P1a 未达成，$(U)$ 未动。")
new_next=(r"下一动作（唯一化，R2315-A）：① 测 $W_5$（$n=6,m=10$）与 $Q_3$（$n=8,m=12$）的深度 $1/2$ 缺陷；② 对深度 $2$ 充分性给纸面表述（复合移动的保森林性与类条件）；③ 把深度 $2$ 证书用于 ER 2-核的 3-连通核；④ 低优先 $(U)$ 的 F24 余项定号。")

rblock=[
r"**R2315-A（$K_5$ 度 $6$ 的深度 $2$ 修复与九图逐度证书闭合；COMPUTATIONALLY_VERIFIED-精确证书）**：探针头：$\mathcal G=T_{\rm c}\succeq_{\rm coeff}0$（均匀 $t$、单图、内点），对象 = 度级二分图的复合移动闭包，量词 = 每图每度，定义域 = 所列九图，状态 `COMPUTATIONALLY_VERIFIED`；$\mathcal P_1$ = 深度 $2$ 是否修复 R2314-A(iv) 的 $4$ 个无像点；$\mathcal P_2$ = 复合移动的一般上界。",
r"**R2315-A(i)（深度 $2$ 修复；精确）**：取 R2314-A 的初等移动族 $\mathcal M$，对 $K_5$ 度 $6$ 的四个无像点各取 $\mathcal M$-图的两步闭包：可达森林对分别 $77/46/110/76$ 个（含自身），其中正对新增 $305$ 条边；把这些边加入 R2314-A(ii) 的二分图后重跑最大匹配，unmatched 由 $4$ 降为 $0$。故 $K_5$ 度 $6$ 有深度 $2$ 的显式注入；四个原像的每一个像至多需两次初等移动（保总度、保两侧森林性、逐边可核）。",
r"**R2315-A(ii)（九图闭合；精确账本）**：与 R2314-A(ii) 合并，九个具名图全部有逐度匹配证书：$K_4$（$152$ 坏对）、$C_5$（$217$）、$C_6$（$945$）、$W_4$（$1\,876$）、$K_{3,3}$（$20\,992$）、三棱柱（$11\,932$）、$P_4$（$24$）、$\theta_{222}$（$1\,458$）、$K_5$（$6\,693$，其中度 $6$ 用深度 $2$）。前八图用 $\mathcal M$ 的深度 $1$ 即闭合；$K_5$ 度 $0$--$5$ 深度 $1$ 闭合、度 $6$ 需深度 $2$。",
r"**R2315-A(iii)（结构读法与新的主靶）**：R2314-A(iv) 的「首个 Hall 阻碍」不是真阻碍，而是深度 $2$ 效应；初等移动图的平方在 $K_5$ 上闭合。由此把证书义务改写为单条结构猜想（深度 $2$ 充分性）：对一切（多重）图与一切总度，坏行 ${\rm cl}R=n$ 到正锥 $A\times B$ 的注入都可用 $\mathcal M$ 的两步复合实现。若成立，$\mathcal K$ 化为固定半径 $2$ 的局部匹配定理，既不需要全局匹配，也不需要宽度随 $n$ 增长的搬移；这与 R2138-C 的桶级「宽 $3$ 整路」现象形成对照（对象与量词不同）。",
r"**R2315-A(iv)（边界与诚实项）**：只验证九图；$K_6$（$m=15$）、$W_5$（$n=6,m=10$）与 $Q_3$（$n=8,m=12$）未测（全森林对枚举规模 $10^8$--$10^9$，需剪枝）。深度 $2$ 的「$305$ 条新边」依赖 R2314-A 的初等族定义，换族则计数改变；未证明深度 $2$ 对一般图成立，也未证明任何图需要深度 $>2$。不得把九图闭合写成 $n\le9$ 穷举或一般定理。",
r"**R2315-A(v)（门与关系）**：门：`research/r2313/k5_depth2.py`、`k5_depth2_dump.py`、JSON `k5_depth2_cert.json`（四点的可达数 $77/46/110/76$、新边 $305$、after\_unmatched $0$）；`matching_cert.py` 为初等族引擎，`matching_cert_summary.json` 为八图汇总。关系：修复 R2314-A(iv) 的定性（Hall 阻碍 → 深度 $2$ 效应），保留其深度 $1$ 的精确计数；不推翻 R2314-A(iii) 的 $\mu$-混合必要性（三棱柱深度 $1$ 的缺口由同侧替换修复）。",
]

kill=(r"补充判死（R2315-A）：禁止把 R2314-A(iv) 的 $4$ 个无像点读作真 Hall 阻碍（深度 $2$ 闭包已修复，JSON `k5_depth2_cert.json`）；禁止把九图闭合当作一般定理（$K_6/W_5/Q_3$ 未测）；禁止把深度 $2$ 充分性当作已证（仅为新靶）。")
queue=(r"当前队首（2026-11-06，R2315-A 后）：① $W_5$/$Q_3$ 的深度 $1/2$ 缺陷测量（$W_5$ $n=6,m=10$ 可行；$Q_3$ $n=8,m=12$ 需剪枝）；② 深度 $2$ 充分性的纸面表述与反例搜索（最小可能反例 $K_6$）；③ 深度 $2$ 证书用于 ER 2-核 3-连通核；④ 保留 R2312-A 的 $\partial'$ 与 R2313-A 的 last-crossing 度为并行；⑤ 低优先 $(U)$ 的 F24 余项定号。两项两轮无实质推进则回到 $(L)$ 的层熵律。历史分层路线保留如下，不再作为主攻。")
review=(r"R2315 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：$K_5$ 的深度 $1$ Hall 阻碍由深度 $2$ 复合移动修复、九图逐度证书闭合，属证据与瓶颈刻画级增量，不含 P1a 定理，期刊档次不变（二区）。硬伤：① 深度 $2$ 修复只对 $K_5$ 的 $4$ 个点验证，未证明九图之外的任何情形；② 「$305$ 条新边」依赖 R2314-A 的初等族定义，换族则数字不同；③ 深度 $2$ 充分性是新猜想，未给纸面证明，也未排除 $K_6/W_5$ 需更深；④ 匹配由 scipy 求得，证书须以脚本复跑逐边复核；⑤ 不得把九图闭合写成 $n\le9$ 穷举或一般定理。升档路径：① $W_5/Q_3$ 深度门；② 深度 $2$ 充分性的结构证明；③ ER 2-核应用。改进以通过审查为准。")

i9=fu('最新 R = R2314-A。'); lines[i9]=new_status
i11=fu('净结论：'); lines[i11]=new_net
i13=fu('下一动作（唯一化，R2314-A）：'); lines[i13]=new_next
i_d=fu('(Δ行 +9, ΔB +5476)')
lines[i_d+1:i_d+1]=rblock
i_last=i_d+len(rblock)
lines.insert(i_last+1,'(Δ行 +0, ΔB +0)')
i_k=fu('补充判死（R2314-A）：'); lines.insert(i_k+1,kill)
i_q=fu('当前队首（2026-11-06，R2314-A 后）：'); lines[i_q]=queue
i_r=fu('R2314 弧审稿结论'); lines.insert(i_r+1,review)

new_s='\n'.join(lines)
dl=new_s.count('\n')+1-old_l
dummy=new_s.replace('(Δ行 +0, ΔB +0)','(Δ行 +%d, ΔB +%d)'%(dl,0))
extra=len(dummy.encode('utf-8'))-old_b
final=new_s.replace('(Δ行 +0, ΔB +0)','(Δ行 +%d, ΔB +%d)'%(dl,extra))
assert final.count('$')%2==0 and '|' not in final and '\t' not in final and '\r' not in final
shutil.copy2(P,BAK)
tmp=P+'.tmp'
io.open(tmp,'w',encoding='utf-8',newline='').write(final)
os.replace(tmp,P)
print('OLD',old_l,old_b,'NEW',final.count('\n')+1,len(final.encode('utf-8')),'delta',dl,extra)
