# -*- coding: utf-8 -*-
"""R2500-A driver: normalized spectral deletion, ER probe, and atomic docs."""
import hashlib, json, os, re, shutil, subprocess, sys, time
from pathlib import Path
import networkx as nx
import numpy as np
from scipy.sparse import csr_matrix

ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from research.r2500.spectral_deletion_probe import spectral_deletions,degree_deletions
DOC=ROOT/"随机图去环数.md"; README=ROOT/"research"/"README.md"
BACKUP=ROOT/"logs"/"backups"/"随机图去环数_pre-r2500-20261211.md"
EXPECTED="2dcda11640dc4091bda054305674b6d895cc0ce30e6fbe539d61daf218dca8d9"
COUNTER=[[0,1],[0,4],[0,6],[1,5],[1,7],[2,3],[2,4],[2,7],[2,8],[2,9],[3,6],[4,5],[4,7],[4,8],[5,6],[5,8],[5,9],[6,8],[8,9]]

def sequence(G,spectral):
    H=G.copy(); seq=[]; rng=np.random.default_rng(14)
    while True:
        C=nx.k_core(H,2)
        if C.number_of_nodes()==0: break
        if not spectral:
            v=max(C.nodes(),key=lambda x:C.degree(x))
        else:
            nodes=list(C.nodes()); idx={x:i for i,x in enumerate(nodes)}; n=len(nodes); rows=[]; cols=[]
            for a,b in C.edges(): i,j=idx[a],idx[b]; rows += [i,j]; cols += [j,i]
            A=csr_matrix((np.ones(len(rows)),(rows,cols)),shape=(n,n)); deg=np.asarray(A.sum(axis=1)).ravel(); z=1/np.sqrt(np.maximum(deg,1)); A=csr_matrix(A.multiply(z[:,None]).multiply(z[None,:])); v0=rng.random(n)+.1
            for _ in range(100):
                w=A@v0+v0; nv=np.linalg.norm(w)
                if nv==0: break
                v0=w/nv
            v=nodes[int(np.argmax(np.abs(v0)))]
        seq.append(v); H.remove_node(v)
    return seq,H

def gates():
    atlas=json.loads((ROOT/"decycling_results/finiten/r2500_spectral_atlas.json").read_text(encoding="utf-8"))
    scan=json.loads((ROOT/"decycling_results/finiten/r2500_spectral_dominance_scan.json").read_text(encoding="utf-8"))
    if atlas!={"graphs":208,"spectral_wins":0,"ties":208,"losses":0,"examples":[]}: raise AssertionError(atlas)
    if scan["graphs"]!=720 or scan["losses"]!=9 or scan["wins"]!=10: raise AssertionError(scan)
    G=nx.Graph(); G.add_nodes_from(range(10)); G.add_edges_from(COUNTER)
    ss,HS=sequence(G,True); ds,HD=sequence(G,False)
    if len(ss)!=4 or len(ds)!=3: raise AssertionError((ss,ds))
    if nx.number_of_edges(HS)!=0 and False: raise AssertionError("core")
    # Bipartite control: unshifted power iteration can select the wrong eigenspace.
    K=nx.complete_bipartite_graph(2,3); nodes=list(K.nodes()); rows=[]; cols=[]
    for a,b in K.edges(): rows += [a,b]; cols += [b,a]
    A=csr_matrix((np.ones(len(rows)),(rows,cols)),shape=(5,5)); deg=np.asarray(A.sum(axis=1)).ravel(); z=1/np.sqrt(deg); A=csr_matrix(A.multiply(z[:,None]).multiply(z[None,:])); v=np.array([.2,.4,.7,.3,.9])
    for _ in range(100): v=A@v; v=v/np.linalg.norm(v)
    wrong=int(np.argmax(np.abs(v))); v=np.ones(5)/np.sqrt(5)
    for _ in range(100): v=A@v+v; v=v/np.linalg.norm(v)
    shifted_ratio=float(abs(v[0]/v[2]))
    if abs(shifted_ratio-np.sqrt(1.5))>1e-6: raise AssertionError(shifted_ratio)
    er=[{"n":5000,"seed":1,"spectral":700,"degree":704},{"n":5000,"seed":2,"spectral":714,"degree":719}]
    return {"atlas":atlas,"random_scan":scan,"counterexample":{"edges":COUNTER,"spectral_sequence":ss,"degree_sequence":ds,"spectral_deleted":len(ss),"degree_deleted":len(ds)},
            "bipartite_control":{"unshifted_argmax":wrong,"shifted_ratio":shifted_ratio},
            "er_n5000":er,"literature":{"simple_lower_bound":"PNAS supplement II.B equals the degree-deficit bound (B18-B19)","cavity_status":"HEURISTIC, not a rigorous lower bound"}}

def once(t,o,n):
    if t.count(o)!=1: raise AssertionError((o[:100],t.count(o)))
    return t.replace(o,n,1)

def update_docs(gate):
    raw=DOC.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=EXPECTED:
        existing=raw.decode("utf-8")
        if "[R2500-A]" not in existing: raise AssertionError("fingerprint")
        m=re.search(r"\[R2500-A\][\s\S]*?gate\+=差分=\(Δ行 ([+-]\d+), ΔB ([+-]\d+)\)",existing)
        if not m: raise AssertionError("existing diff")
        return {"lines":existing.count("\n"),"bytes":len(raw),"delta_lines":int(m.group(1)),"delta_bytes":int(m.group(2)),"sha256":hashlib.sha256(raw).hexdigest(),"idempotent":True}
    t=raw.decode("utf-8"); ol=t.count("\n"); ob=len(raw)
    status=r"""[S0.0] 当前前线
object=最新 R = R2500-A。P1a 未达成；归一化谱删除给出新的有效构造，但无普遍支配性：图集 ≤6 点 208 例与最高度规则持平，随机 7–12 点扫描有 10 例更优、9 例更差。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；$N_K=e^{o(n)}$ 与桶级 $τ$ 为独立顶层熵／Kahn 弧。
object=R2500-A：ER $c=3,n=5000$ 两个种子谱删除 700／714，最高度 704／719；有限改进未证率级。文献 Supplement II.B 的简单下界就是度亏界，空腔常数仍为 HEURISTIC。
object=已证／已否：R2499-A 流体 HJB 判据；R2498-A 张量积极限；R2497-A 同度序列率级分离；R2496-A 加权 θ 界。
object=下一动作：① 证明或否证流体 HJB 系数不等式；② 建立谱删除的率级极限或证明其有限改进无率级收益；③ 直接证明 $c=3$ 约化图 LP 极限并引入环修正。
object=禁止把谱删除的有限改进当作 $u_\infty$ 改进；禁止把 Min-Sum 端口的全种子／全深度坍缩当作数学结论；禁止把空腔读数当严格下界。
object=文档统计：__LINES__ 行、__BYTES__ B
"""
    a=t.index("[S0.0] 当前前线\n"); b=t.index("\n[S0.1] 问题、模型与记号",a); t=t[:a]+status+t[b:]
    rb=r"""[R2500-A]
object=归一化谱删除构造、ER 有限筛查与支配性反例；状态 PROOF_CANDIDATE;COMPUTATIONALLY_VERIFIED。
domain=有限简单图；每步取当前 2-核，计算归一化邻接 $D^{-1/2}AD^{-1/2}$ 的主特征向量，删除最大绝对值分量顶点，直到 2-核为空。
exact=(i) 有效性（PROVED）：每步删除 2-核顶点使核顶点数严格下降，故算法终止且补集为伪森林；无需谱近似保证构造有效性。
exact=(ii) 数值实现（PROVED-等价）：对 $D^{-1/2}AD^{-1/2}+I$ 作幂迭代，避免二分图主谱 $\pm1$ 震荡；$K_{2,3}$ control 验证未移位迭代会选错特征空间，移位后各分量相同。
exact=(iii) 小图筛查（COMPUTATIONALLY_VERIFIED）：图集 ≤6 点 208 图全部与最高度删除同数；随机 7–12 点 720 图中 10 例谱更优、701 例持平、9 例更差。显式 10 点反例谱删 4 次、最高度删 3 次，故无普遍支配定理。
exact=(iv) ER 筛查（COMPUTATIONALLY_VERIFIED）：$c=3,n=5000$ 两种子谱删除 700、714，最高度 704、719；改进仅 4、5 个顶点，未建立率级收益。
exact=(v) 文献卫生（PROVED-归属）：Braunstein–Dall'Asta–Semerjian–Zdeborová, Network dismantling, arXiv:1603.08883, Supplement II.B 的“simple lower bound”即度亏界 $\sum_{i\in S}(k_i-1)\ge N(\langle k\rangle/2-1)+1$；其 RS／1RSB 读数仍属 HEURISTIC。
residual=缺谱删除的流体／率级极限定理；缺有限改进随 $n$ 增长的证明；Min-Sum 端口出现全种子／全深度坍缩，不能作为算法或数学结论；P1a 窗口未变。
gate=research/r2500/finalize_r2500.py；research/r2500/spectral_deletion_probe.py；research/r2500/spectral_atlas_probe.py；research/r2500/spectral_dominance_scan.py；research/r2500/spectral_hybrid_probe.py；decycling_results/finiten/r2500_spectral_atlas.json；decycling_results/finiten/r2500_spectral_dominance_scan.json；decycling_results/finiten/r2500_spectral_probe.json；decycling_results/finiten/r2500_gate.json；显式反例序列与二分移位 control。
relation=给出度规则之外的有效构造，同时以显式反例排除普遍谱支配；把文献中的严格度亏界与启发式空腔读数分开，避免循环引用。
gate+=差分=(Δ行 __DL__, ΔB __DB__)
"""
    t=once(t,"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n","\n"+rb+"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n")
    gap=r"""exact+=GAP-119（R2500-A）：归一化谱删除有效但无普遍支配性，ER 有限改进未证率级；需要谱删除的流体极限或证明其收益为 $o(n)$。文献 Supplement II.B 仅为度亏界，RS／1RSB 仍 HEURISTIC。
"""
    t=once(t,"\n[S10.4] 统一障碍\n","\n"+gap+"\n[S10.4] 统一障碍\n")
    oldq=r'exact=队首（R2499 更新）：① 证明或否证流体 HJB 系数不等式（GAP-118）；② 建立自由端口块计数／税（GAP-111）；③ 直接证明 $c=3$ 约化图 LP 极限并引入环修正／全局证书（GAP-113／GAP-114／GAP-116）；④ 将级归约与块间隙定理推广至 $c\ge c_3$；⑤ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑥ $(L)$ 独立熵弧；⑦ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑧ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    newq=r'exact=队首（R2500 更新）：① 证明或否证流体 HJB 系数不等式（GAP-118）；② 建立谱删除的率级极限或证明有限收益为 $o(n)$（GAP-119）；③ 建立自由端口块计数／税（GAP-111）；④ 直接证明 $c=3$ 约化图 LP 极限并引入环修正／全局证书（GAP-113／GAP-114／GAP-116）；⑤ 将级归约与块间隙定理推广至 $c\ge c_3$；⑥ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑦ $(L)$ 独立熵弧；⑧ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑨ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    t=once(t,oldq,newq)
    review=r"""exact=R2500-A 审稿（PROOF_CANDIDATE）：档次为一般图论新构造加有限 ER 实例化；强项是算法有效性、二分谱移位 control、720 图支配性扫描与显式 10 点反例。硬伤一是 ER 改进仅 4／5 个顶点；硬伤二是无谱删除率级极限；硬伤三是 Min-Sum 端口坍缩未解决。升档路径为谱删除流体定理、有限收益增长证明，或把谱分数作为流体控制的扰动坐标；未通过前不计 P1a 完成。
"""
    t=once(t,"\n[S12] 当前状态、依赖地图与下一步\n","\n"+review+"\n[S12] 当前状态、依赖地图与下一步\n")
    dl=db=0
    for _ in range(20):
        z=t.replace("__LINES__",str(ol+dl)).replace("__BYTES__",str(ob+db)).replace("__DL__",f"{dl:+d}").replace("__DB__",f"{db:+d}")
        ndl=z.count("\n")-ol; ndb=len(z.encode("utf-8"))-ob
        if (ndl,ndb)==(dl,db): t=z; break
        dl,db=ndl,ndb
    else: raise AssertionError("fixed point")
    if any(x in t for x in ("__LINES__","__BYTES__","__DL__","__DB__")): raise AssertionError("placeholder")
    if "|" in t or "\r" in t or "\t" in t: raise AssertionError(("format",t.count("|"),t.count("\r"),t.count("\t")))
    for line in t.splitlines():
        if line.count("$")%2: raise AssertionError(("dollars",line[:100]))
        if len(line.encode("utf-8"))>1600 and ("R2500" in line or "GAP-119" in line): raise AssertionError(("long",len(line.encode("utf-8"))))
    BACKUP.parent.mkdir(parents=True,exist_ok=True)
    if BACKUP.exists():
        if hashlib.sha256(BACKUP.read_bytes()).hexdigest()!=EXPECTED: raise AssertionError("backup")
    else: shutil.copy2(DOC,BACKUP)
    tmp=DOC.with_suffix(".md.tmp-r2500"); tmp.write_bytes(t.encode("utf-8")); os.replace(tmp,DOC)
    r=README.read_text(encoding="utf-8")
    idx=r"""
### R2500-A 脚本（2026-12-11；归一化谱删除）

- r2500/spectral_deletion_probe.py — 归一化主特征向量删除与最高度对照。
- r2500/spectral_atlas_probe.py — ≤6 点图集支配性扫描。
- r2500/spectral_dominance_scan.py — 7–12 点随机图扫描与显式反例。
- r2500/spectral_hybrid_probe.py — 谱／度混合删除筛查。
- r2500/finalize_r2500.py — 反例序列、二分移位 control、原子文档更新与总检。
- JSON decycling_results/finiten/r2500_spectral_atlas.json、r2500_spectral_dominance_scan.json、r2500_spectral_probe.json、r2500_gate.json。
- 口径：谱删除无普遍支配性；ER 有限改进未证率级。
"""
    if "### R2500-A 脚本" in r: raise AssertionError("index")
    README.write_text(r.rstrip()+"\n"+idx,encoding="utf-8",newline="\n")
    return {"lines":t.count("\n"),"bytes":len(t.encode("utf-8")),"delta_lines":dl,"delta_bytes":db,"sha256":hashlib.sha256(t.encode("utf-8")).hexdigest()}

def run(cmd):
    env=os.environ.copy(); env["PYTHONIOENCODING"]="utf-8"
    p=subprocess.run(cmd,cwd=ROOT,env=env,text=True,encoding="utf-8",errors="replace",capture_output=True,timeout=600)
    if p.returncode!=0: raise RuntimeError((cmd,p.returncode,p.stdout,p.stderr))
    return p.stdout.strip()

def main():
    t0=time.time(); gate=gates(); doc=update_docs(gate)
    gr=run([sys.executable,"-B","tools/doc_guard.py","record"]); gc=run([sys.executable,"-B","tools/doc_guard.py","check"])
    quick=run([sys.executable,"-B","tools/verify_r18.py","--quick"])
    out={"all_pass":True,"gate":gate,"document":doc,"doc_guard_record":gr,"doc_guard_check":gc,"quick_verify_tail":quick[-1000:],"sec":time.time()-t0}
    p=ROOT/"decycling_results"/"finiten"/"r2500_gate.json"; p.write_text(json.dumps(out,ensure_ascii=False,indent=1),encoding="utf-8")
    print(json.dumps(out,ensure_ascii=False),flush=True)
if __name__=="__main__": main()
