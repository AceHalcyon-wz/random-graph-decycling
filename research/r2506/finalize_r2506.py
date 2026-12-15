# -*- coding: utf-8 -*-
"""R2506-A driver: fixed-degree delocalization literature boundary and truncation tax."""
import hashlib, json, math, os, re, shutil, subprocess, sys, time
from pathlib import Path
import networkx as nx
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
DOC=ROOT/"随机图去环数.md"; README=ROOT/"research"/"README.md"
BACKUP=ROOT/"logs"/"backups"/"随机图去环数_pre-r2506-20261212.md"
EXPECTED="2fcd02730e90a27f4121ef18a0be8ebc555f0def202b0d61fe47295865d0b072"
LAM=2.8214393721220787; NU2=0.7725471287721577

def phi(G):
    nodes=list(G.nodes()); n=len(nodes); best=n
    for mask in range(1<<n):
        H=G.subgraph([nodes[i] for i in range(n) if (mask>>i)&1])
        if all(H.subgraph(C).number_of_edges()<=len(C) for C in nx.connected_components(H)):
            best=min(best,n-mask.bit_count())
    return best

def gates():
    tails=[]
    for K in (5,10,20,40,80):
        probs=[math.exp(-LAM)]
        for kk in range(1,200): probs.append(probs[-1]*LAM/kk)
        t=sum(probs[K+1:])/NU2
        tails.append({"K":K,"tail_mass":t})
    if any(tails[i]["tail_mass"]<=tails[i+1]["tail_mass"] for i in range(len(tails)-1)): raise AssertionError(tails)
    # Exact deterministic truncation inequality on all atlas graphs with at most 6 vertices.
    rows=[]
    for G in nx.graph_atlas_g():
        n=G.number_of_nodes()
        if n==0 or n>6: continue
        p=phi(G)
        for K in (2,3,4):
            Hset={v for v in G if G.degree(v)>K}; H=G.copy(); H.remove_nodes_from(Hset); q=phi(H)
            if not (p-len(Hset)<=q<=p): raise AssertionError((list(G.edges()),K,p,q,len(Hset)))
            rows.append({"n":n,"K":K,"phi":p,"truncated_phi":q,"removed":len(Hset)})
    return {"poisson_tail":tails,"atlas_truncation_checks":len(rows),
            "deterministic_inequality":"phi(G)-\lvert H_K\rvert <= phi(G-H_K) <= phi(G)",
            "fluid_consequence":"For K→∞ slowly, the high-degree mass is o(1), so bounded-degree truncation preserves the CoreHD fluid limit; the deletion-number tax is o(n).",
            "literature":"Alt-Ducatez-Knowles arXiv:2109.03227 Theorem 1.1 requires d >= b log N; it does not cover fixed average degree c=3. The optimal sqrt(log n/n) all-eigenvector bound is open. A bounded-degree irregular-core local law is still required."}

def once(t,o,n):
    if t.count(o)!=1: raise AssertionError((o[:100],t.count(o)))
    return t.replace(o,n,1)

def update_docs(gate):
    raw=DOC.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=EXPECTED:
        existing=raw.decode("utf-8")
        if "[R2506-A]" not in existing: raise AssertionError("fingerprint")
        m=re.search(r"\[R2506-A\][\s\S]*?gate\+=差分=\(Δ行 ([+-]\d+), ΔB ([+-]\d+)\)",existing)
        if not m: raise AssertionError("existing diff")
        return {"lines":existing.count("\n"),"bytes":len(raw),"delta_lines":int(m.group(1)),"delta_bytes":int(m.group(2)),"sha256":hashlib.sha256(raw).hexdigest(),"idempotent":True}
    t=raw.decode("utf-8"); ol=t.count("\n"); ob=len(raw)
    status=r"""[S0.0] 当前前线
object=最新 R = R2506-A。P1a 未达成；固定平均度 ER 的最优特征向量离域界仍是开放问题，不能用 $d\ge b\log N$ 的定理冒充 $c=3$ 结果；改走有界度截断加局部律路线。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；$N_K=e^{o(n)}$ 与桶级 $τ$ 为独立顶层熵／Kahn 弧。
object=R2506-A：2-核高度尾质量 $T_K=\nu_2^{-1}\Pr(\mathrm{Pois}(\lambda)>K)$，$K\to\infty$ 时为 $o(1)$；确定性 $\varphi(G)-\lvert H_K\rvert\le\varphi(G-H_K)\le\varphi(G)$，截断税为 $o(n)$。
object=已证／已否：R2505-A 谱扰动预算；R2504-A 自然尺度；R2503-A 选择偏差；R2502-A 平衡扩展。
object=下一动作：① 为有界度不规则 2-核建立归一化邻接局部律／离域；② 证明空腔分数范围尺度；③ 回到 $c=3$ 约化图 LP 极限。
object=禁止把对数度定理用于固定 $c$；禁止把最优离域猜想当作已知；禁止忽略截断税或把截断税说成精确零。
object=文档统计：__LINES__ 行、__BYTES__ B
"""
    a=t.index("[S0.0] 当前前线\n"); b=t.index("\n[S0.1] 问题、模型与记号",a); t=t[:a]+status+t[b:]
    rb=r"""[R2506-A]
object=固定平均度 ER 离域文献边界、2-核高度尾与截断税；状态 PROOF_CANDIDATE;COMPUTATIONALLY_VERIFIED。
domain=ER $c=3$ 的 2-核，度律 $\mu_k=\Pr(\mathrm{Pois}(\lambda)=k)/\nu_2$（$k\ge2$），$\lambda=2.8214393721220787$、$\nu_2=0.7725471287721577$；$H_K=\{v:d_v>K\}$。
exact=(i) 尾质量（PROVED）：$\mu(H_K)=T_K=\nu_2^{-1}\Pr(\mathrm{Pois}(\lambda)>K)$，故任意 $K\to\infty$ 时 $T_K\to0$；这给有界度截断的率级税。
exact=(ii) 确定性截断（PROVED）：$\varphi(G)-\lvert H_K\rvert\le\varphi(G-H_K)\le\varphi(G)$。右界由最优删集限制得到，左界把 $H_K$ 加回任意 $G-H_K$ 删集。
exact=(iii) 流体后果（PROOF_CANDIDATE）：$K\to\infty$ 缓慢时高度质量为 $o(1)$，CoreHD 度分布 ODE 的截断极限不变；有界度核上证明谱平衡后可加回 $o(n)$ 高度税。
exact=(iv) 文献卫生（PROVED-归属）：Alt–Ducatez–Knowles, arXiv:2109.03227 Theorem 1.1 要求 $d\ge b\log N$，不覆盖固定 $c=3$；稀疏 ER 全特征向量 $\sqrt{\log n/n}$ 最优界仍为开放问题。不能把 R2505-A 的离域条件标为已有定理。
exact=(v) 有限验证（COMPUTATIONALLY_VERIFIED）：Poisson 尾 $K=5,10,20,40,80$ 严格下降；≤6 点图集乘 $K=2,3,4$ 的精确 $\varphi$ 截断不等式全部通过。
residual=尚缺有界度不规则 2-核的归一化邻接局部律／离域；尚缺高度截断后的谱分数范围证明；P1a 窗口未变。
gate=research/r2506/finalize_r2506.py；decycling_results/finiten/r2506_gate.json；Poisson 尾精确枚举、图集 φ 全子集精确 control；文献 arXiv:2109.03227 定理域核对。
relation=把 GAP-124 从“固定度全特征向量开放猜想”改为“有界度局部律＋可忽略高度税”的可执行路线，并纠正文献适用范围。
gate+=差分=(Δ行 __DL__, ΔB __DB__)
"""
    t=once(t,"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n","\n"+rb+"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n")
    gap=r"""exact+=GAP-125（R2506-A）：固定 $c=3$ 的全特征向量最优离域界开放；现有对数度定理不适用。可执行路线为有界度不规则核局部律加 $o(n)$ 高度截断税。
"""
    t=once(t,"\n[S10.4] 统一障碍\n","\n"+gap+"\n[S10.4] 统一障碍\n")
    oldq=r'exact=队首（R2505 更新）：① 证明 ER 2-核归一化邻接特征向量离域（GAP-124）；② 证明谱分数范围 $O_p(n^{-1/2}\Delta^{-1/2})$（GAP-123／GAP-122）；③ 证明或否证流体 HJB 系数不等式（GAP-118）；④ 建立自由端口块计数／税（GAP-111）；⑤ 直接证明 $c=3$ 约化图 LP 极限并引入环修正／全局证书（GAP-113／GAP-114／GAP-116）；⑥ 将级归约与块间隙定理推广至 $c\ge c_3$；⑦ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑧ $(L)$ 独立熵弧；⑨ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑩ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    newq=r'exact=队首（R2506 更新）：① 建立有界度不规则 2-核归一化邻接局部律／离域（GAP-125／GAP-124）；② 证明谱分数范围 $O_p(n^{-1/2}\Delta^{-1/2})$（GAP-123／GAP-122）；③ 证明或否证流体 HJB 系数不等式（GAP-118）；④ 建立自由端口块计数／税（GAP-111）；⑤ 直接证明 $c=3$ 约化图 LP 极限并引入环修正／全局证书（GAP-113／GAP-114／GAP-116）；⑥ 将级归约与块间隙定理推广至 $c\ge c_3$；⑦ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑧ $(L)$ 独立熵弧；⑨ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑩ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    t=once(t,oldq,newq)
    review=r"""exact=R2506-A 审稿（PROOF_CANDIDATE）：档次为文献适用性纠正加严格截断税；强项是 Poisson 尾、确定性 φ 截断不等式、图集精确验证和对开放猜想的明确标注。硬伤一是有界度不规则核局部律未证；硬伤二是截断后谱规则与原规则的关系需流体层证明；硬伤三是条件路线不改变 P1a。升档路径为有界度配置模型的归一化邻接局部律；未通过前不计 P1a 完成。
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
        if len(line.encode("utf-8"))>1600 and ("R2506" in line or "GAP-125" in line): raise AssertionError(("long",len(line.encode("utf-8"))))
    BACKUP.parent.mkdir(parents=True,exist_ok=True)
    if BACKUP.exists():
        if hashlib.sha256(BACKUP.read_bytes()).hexdigest()!=EXPECTED: raise AssertionError("backup")
    else: shutil.copy2(DOC,BACKUP)
    tmp=DOC.with_suffix(".md.tmp-r2506"); tmp.write_bytes(t.encode("utf-8")); os.replace(tmp,DOC)
    r=README.read_text(encoding="utf-8")
    idx=r"""
### R2506-A 脚本（2026-12-12；离域文献边界与截断税）

- r2506/finalize_r2506.py — Poisson 高度尾、图集 φ 截断精确验证、原子文档更新与总检。
- JSON decycling_results/finiten/r2506_gate.json。
- 口径：固定 c 的最优离域界开放；改用有界度局部律加 o(n) 截断税。
"""
    if "### R2506-A 脚本" in r: raise AssertionError("index")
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
    p=ROOT/"decycling_results"/"finiten"/"r2506_gate.json"; p.write_text(json.dumps(out,ensure_ascii=False,indent=1),encoding="utf-8")
    print(json.dumps(out,ensure_ascii=False),flush=True)
if __name__=="__main__": main()
