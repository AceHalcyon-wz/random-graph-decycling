# -*- coding: utf-8 -*-
import io, os, shutil
P=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BAK=r'D:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_pre_R2316.md'
s=io.open(P,'r',encoding='utf-8',newline='').read()
old_b=len(s.encode('utf-8')); old_l=s.count('\n')+1
lines=s.split('\n'); assert lines[-1]==''
def fu(pref):
    idx=[i for i,ln in enumerate(lines) if ln.startswith(pref)]
    assert len(idx)==1,(pref,idx); return idx[0]
new_status=(r"最新 R = R2316-A。**$W_5$ 度级证书闭合，$K_5$ 度 $6$ 的深度 $2$ 需求是特例**：$W_5$（$n=6,m=10$）上坏对 $22\,176$、正对 $29\,848$、匹配边 $920\,704$，度 $0$--$8$ 全部 unmatched $0$，只用 R2314-A 的初等族（无深度 $2$）。故十具名图（九图加 $W_5$）有逐度匹配证书；$K_5$ 度 $6$ 仍是唯一需深度 $2$ 的点，说明该阻碍与图规模无关而是完全图局部构型效应。P1a 未达成，$(U)$ 未动。")
new_net=(r"净结论：度级证书机器在十图上闭合；$K_5$ 度 $6$ 的深度 $2$ 需求是特例而非规模效应。$\mathcal K$ 的证书义务仍可表述为固定半径 $2$ 的局部匹配，但「深度 $2$ 充分」的证据仍只在十图。P1a 未达成，$(U)$ 未动。")
new_next=(r"下一动作（唯一化，R2316-A）：① $Q_3$（$n=8,m=12$）与 $K_6$（$m=15$）的深度 $1/2$ 门（需补集/剪枝枚举）；② 把 $K_5$ 度 $6$ 的四对构型抽象为「四圈加三角形」紧配置并给出深度 $2$ 的纸面引理；③ 深度 $2$ 证书用于 ER 2-核 3-连通核；④ 低优先 $(U)$ 的 F24 余项定号。")
rblock=[
r"**R2316-A（$W_5$ 的逐度证书闭合与 $K_5$ 深度 $2$ 的特例性；COMPUTATIONALLY_VERIFIED-精确证书）**：探针头：$\mathcal G=T_{\rm c}\succeq_{\rm coeff}0$，对象 = 度级二分匹配，量词 = 每图每度，定义域 = $W_5$ 与十图清单，状态 `COMPUTATIONALLY_VERIFIED`；$\mathcal P_1$ = 更大稠密轮是否仍需深度 $2$；$\mathcal P_2$ = $K_5$ 阻碍是否为规模效应。",
r"**R2316-A(i)（$W_5$ 闭合；精确）**：$W_5$（心 $0$ 加圈 $1$--$2$--$3$--$4$--$5$--$1$，$n=6,m=10$，三终端 $0,1,2$）上坏对 $22\,176$、正对 $29\,848$、匹配边 $920\,704$；度 $0$--$8$ 的 unmatched 依次 $0,0,0,0,0,0,0,0,0$（每度左点数 $1,17,134,641,2\,040,4\,441,6\,492,5\,869,2\,541$）。只用 R2314-A 的初等族 $\mathcal M$（含 $\le3$ 边搬移与 $\le2$ 边跨替换），无需深度 $2$。故十具名图（$K_4,C_5,C_6,W_4,K_{3,3}$、三棱柱、$P_4,\theta_{222},K_5,W_5$）全部有逐度匹配证书。",
r"**R2316-A(ii)（特例性读法）**：$W_5$ 的坏对规模是 $K_5$ 的 $3.3$ 倍且含 $10$ 条边，但仍深度 $1$ 闭合；故 R2315-A 的 $K_5$ 度 $6$ 深度 $2$ 需求不是规模效应，而是完全图局部构型（四圈 $0$--$4$--$3$--$1$--$0$ 与三角形 $2$--$3$--$4$ 的紧配置，$R$ 为二边路、$B$ 为四边树）的效应。这把深度 $2$ 猜想收紧为「$K_5$ 型紧配置引理」：若某坏对在深度 $1$ 无像，则其 $R\cup B$ 的支撑含该紧配置，且深度 $2$ 闭包必给像。",
r"**R2316-A(iii)（边界；诚实项）**：只验证 $W_5$；$Q_3$（$n=8,m=12$，全森林对约 $10^7$）与 $K_6$（$m=15$）未测；十图清单不等于一般定理；$K_5$ 型紧配置引理只是从四对构型读出的候选，未证。门：`research/r2313/run_w5.py`（输出即上述计数）；初等族引擎 `matching_cert.py`；JSON 见 `matching_cert_summary.json` 与 `k5_depth2_cert.json`。",
]
i9=fu('最新 R = R2315-A。'); lines[i9]=new_status
i11=fu('净结论：'); lines[i11]=new_net
i13=fu('下一动作（唯一化，R2315-A）：'); lines[i13]=new_next
i_d=fu('(Δ行 +9, ΔB +3653)')
lines[i_d+1:i_d+1]=rblock
i_last=i_d+len(rblock)
lines.insert(i_last+1,'(Δ行 +0, ΔB +0)')
i_q=fu('当前队首（2026-11-06，R2315-A 后）：')
q=(r"当前队首（2026-11-06，R2316-A 后）：① $Q_3$/$K_6$ 的深度门（补集/剪枝枚举）；② $K_5$ 型紧配置引理（四圈加三角形）的纸面证明；③ 深度 $2$ 证书用于 ER 2-核 3-连通核；④ 保留 R2312-A 的 $\partial'$ 与 R2313-A 的 last-crossing 度为并行；⑤ 低优先 $(U)$ 的 F24 余项定号。两项两轮无实质推进则回到 $(L)$ 的层熵律。历史分层路线保留如下，不再作为主攻。")
lines[i_q]=q
i_r=fu('R2315 弧审稿结论')
review=(r"R2316 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：$W_5$ 的 $22\,176$ 个坏对逐度闭合、十图证书清单，属证据级增量，不含 P1a 定理，期刊档次不变（二区）。硬伤：① $W_5$ 是单一图，十图清单不是一般定理；② 「$K_5$ 型紧配置引理」是从四对构型读出的候选，未证；③ $Q_3/K_6$ 未测，深度 $2$ 的普适性仍无证据；④ 匹配由 scipy 求得，须脚本复跑逐边复核；⑤ 不得把十图闭合写成 $n\le10$ 穷举。升档路径：① $Q_3/K_6$ 门；② 紧配置引理的纸面证明；③ ER 2-核应用。改进以通过审查为准。")
lines.insert(i_r+1,review)
new_s='\n'.join(lines)
dl=new_s.count('\n')+1-old_l
dummy=new_s.replace('(Δ行 +0, ΔB +0)','(Δ行 +%d, ΔB +%d)'%(dl,0))
extra=len(dummy.encode('utf-8'))-old_b
final=new_s.replace('(Δ行 +0, ΔB +0)','(Δ行 +%d, ΔB +%d)'%(dl,extra))
assert final.count('$')%2==0 and '|' not in final and '\t' not in final and '\r' not in final
shutil.copy2(P,BAK); tmp=P+'.tmp'
io.open(tmp,'w',encoding='utf-8',newline='').write(final); os.replace(tmp,P)
print('OLD',old_l,old_b,'NEW',final.count('\n')+1,len(final.encode('utf-8')),'delta',dl,extra)
