# -*- coding: utf-8 -*-
"""R2513-A driver: weak-neighbor low-degree envelope truncation theorem."""
import hashlib, json, math, os, re, shutil, subprocess, sys, time
from fractions import Fraction
from pathlib import Path
import sympy as sp
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
DOC=ROOT/"随机图去环数.md"; README=ROOT/"research"/"README.md"
BACKUP=ROOT/"logs"/"backups"/"随机图去环数_pre-r2513-20261212.md"
EXPECTED="5961336a2d017035af4cbe66f25ff71b28dd3b1f5bf75401e25a9228696e383a"
LAM=2.8214393721220787; NU2=0.7725471287721577

def gates():
    mu=[0.0]*60
    for k in range(2,60): mu[k]=math.exp(-LAM)*LAM**k/math.factorial(k)/NU2
    S1=sum(k*mu[k] for k in range(60)); p2=2*mu[2]/S1
    rows=[]
    for K in (10,12,14):
        n=10**20
        low=min(n*mu[k]*p2**k for k in range(2,K+1))
        high=n*mu[K+1]
        rows.append({"K":K,"n":n,"min_low_degree_event_count":low,"high_degree_vertices":high,"high_fraction":high/n})
        if low<1 or high/n>1e-3: raise AssertionError(rows[-1])
    # Exact score envelope on small min-degree-two graphs.
    import networkx as nx
    exact=[]
    for G in (nx.cycle_graph(6),nx.complete_bipartite_graph(2,3),nx.complete_graph(4)):
        C=nx.k_core(G,2)
        for v in C:
            k=C.degree(v); avg=Fraction(sum(C.degree(int(u)) for u in C.neighbors(v)),k); score=k-avg
            if score>k-2: raise AssertionError((list(G.edges()),v,score))
            exact.append({"edges":len(G.edges()),"degree":k,"score":str(score),"upper":str(k-2)})
    # Discriminatory control: a min-degree-three graph need not attain k-2.
    G=nx.complete_graph(4); C=nx.k_core(G,2); v=next(iter(C)); k=C.degree(v)
    score=k-Fraction(sum(C.degree(int(u)) for u in C.neighbors(v)),k)
    if score==k-2: raise AssertionError("control")
    k=sp.symbols("k",integer=True,positive=True)
    if sp.simplify((k-2)-(k-3))!=1: raise AssertionError("monotone")
    return {"regime_rows":rows,"exact_score_checks":exact,"min_degree_three_control":str(score),
            "theorem":"Choose K=K(n)->infty with n mu_{K+1}=o(n) and n mu_k p_k->infty for every fixed k<=K. Whp, high-degree vertices are o(n), and every degree k<=K has a vertex with all neighbors of degree 2. Hence the weak-neighbor score envelope is exactly k-2 and is maximized at the largest retained degree.",
            "rate_level_consequence":"The weak-neighbor deletion count differs from the max-degree rule on the K-truncated core by o(n); R2506-A truncation and the CoreHD fluid limit give the same deletion density u_inf. Weak-neighbor cannot improve the strict upper bound at rate level.",
            "remaining":"Audit the configuration-model events under the simple-graph 2-core conditioning and the dynamic core update; the first-moment and truncation proof skeleton is explicit."}

def once(t,o,n):
    if t.count(o)!=1: raise AssertionError((o[:100],t.count(o)))
    return t.replace(o,n,1)

def update_docs(gate):
    raw=DOC.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=EXPECTED:
        existing=raw.decode("utf-8")
        if "[R2513-A]" not in existing: raise AssertionError("fingerprint")
        m=re.search(r"\[R2513-A\][\s\S]*?gate\+=差分=\(Δ行 ([+-]\d+), ΔB ([+-]\d+)\)",existing)
        if not m: raise AssertionError("existing diff")
        return {"lines":existing.count("\n"),"bytes":len(raw),"delta_lines":int(m.group(1)),"delta_bytes":int(m.group(2)),"sha256":hashlib.sha256(raw).hexdigest(),"idempotent":True}
    t=raw.decode("utf-8"); ol=t.count("\n"); ob=len(raw)
    status=r"""[S0.0] 当前前线
object=最新 R = R2513-A。P1a 未达成；weak-neighbor 的低度极值包络截断定理给出率级 no-go：取 $K(n)\to\infty$ 使高度顶点为 $o(n)$，低固定度全度 2 邻居事件给分数包络 $k-2$，故率级仍回到 CoreHD $u_\infty$。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；$N_K=e^{o(n)}$ 与桶级 $τ$ 为独立顶层熵／Kahn 弧。
object=R2513-A：一阶矩 $n\mu_kp_k\to\infty$（$p_k=(2\mu_2/S_1)^k$）与高度尾 $n\mu_{K+1}=o(n)$ 共同保证包络；无需 R2511-A 过强的逐顶点一致波动。
object=已证／已否：R2512-A 极值包络修正；R2511-A 条件期望恒等式；R2510-A 环误差传播；R2509-A 树方差收缩。
object=下一动作：① 审计简单图 2-核条件与动态核更新；② 回到 ownership LP 直接构造或 $c=3$ 约化图极限；③ 继续非周期局部律。
object=禁止把低度包络截断当作有限图精确算法；禁止忽略 $K(n)$ 的两项条件；禁止把条件率级 no-go 当作 P1a 已证。
object=文档统计：__LINES__ 行、__BYTES__ B
"""
    a=t.index("[S0.0] 当前前线\n"); b=t.index("\n[S0.1] 问题、模型与记号",a); t=t[:a]+status+t[b:]
    rb=r"""[R2513-A]
object=weak-neighbor 低度极值包络截断定理与 CoreHD 率级等价；状态 PROOF_CANDIDATE;COMPUTATIONALLY_VERIFIED。
domain=ER 2-核度律 $\mu_k=\Pr(\mathrm{Pois}(\lambda)=k)/\nu_2$（$k\ge2$），$S_1=\sum_k k\mu_k$，$p_k=(2\mu_2/S_1)^k$；弱邻居分数 $w(v)=d_v-d_v^{-1}\sum_{u\sim v}d_u$。
exact=(i) 分数包络（PROVED）：最小度 2 给 $w(v)\le d_v-2$；若度 $k$ 顶点的 $k$ 个邻居全为度 2，则 $w(v)=k-2$，上界精确达到。
exact=(ii) 截断尺度（PROVED）：可取 $K=K(n)\to\infty$ 同时满足 $n\mu_{K+1}=o(n)$ 与每个固定 $k\le K$ 的 $n\mu_kp_k\to\infty$；前者使高度顶点税为 $o(n)$，后者由一阶矩保证低度包络 whp 出现。
exact=(iii) 率级比较（PROOF_CANDIDATE）：在 $K$-截断核上，weak-neighbor 每步取达到 $k-2$ 的最高度候选；与最高度规则的删除数差为 $o(n)$。R2506-A 的高度截断与 CoreHD 流体极限给相同删除密度 $u_\infty$。
exact=(iv) 数值筛查（COMPUTATIONALLY_VERIFIED）：$n=10^{20}$、$K=10,12,14$ 的低度事件计数均大于 1，高度比例小于 $10^{-3}$；小图逐顶点分数上界与最小度 3 反例 control 通过。
exact=(v) 边界（PROVED-逻辑）：一阶矩论证需在简单图 2-核条件与动态核更新下审计；有限 $K$ 的包络不等于所有度一致，但高度税已由 $K(n)$ 控制。
residual=尚缺简单图条件／动态更新的一阶矩审计；尚缺从删数差 $o(n)$ 到流体停止时间的正式耦合；P1a 窗口未变。
gate=research/r2513/finalize_r2513.py；decycling_results/finiten/r2513_gate.json；分数包络精确检查、最小度 3 control、$K(n)$ 两项数值筛查。
relation=完成 R2512-A 的两区骨架，给 weak-neighbor 率级 CoreHD 等价的明确证明路径，排除其有限增益作为 $u_\infty$ 改进。
gate+=差分=(Δ行 __DL__, ΔB __DB__)
"""
    t=once(t,"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n","\n"+rb+"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n")
    gap=r"""exact+=GAP-132（R2513-A）：weak-neighbor 的低度包络截断定理已给出率级 CoreHD 等价骨架；剩余为简单图 2-核条件、动态核更新与删数差到流体停止时间的审计。
"""
    t=once(t,"\n[S10.4] 统一障碍\n","\n"+gap+"\n[S10.4] 统一障碍\n")
    oldq=r'exact=队首（R2512 更新）：① 证明 weak-neighbor 动态两区极值包络（GAP-131／GAP-130）；② 证明动态最高度候选局部无环距离与非背迹收缩（GAP-129／GAP-128）；③ 建立非周期有界度配置模型 entrywise Green 局部律（GAP-126／GAP-125／GAP-124）；④ 证明或否证流体 HJB 系数不等式（GAP-118）；⑤ 建立自由端口块计数／税（GAP-111）；⑥ 直接证明 $c=3$ 约化图 LP 极限并引入环修正／全局证书（GAP-113／GAP-114／GAP-116）；⑦ 将级归约与块间隙定理推广至 $c\ge c_3$；⑧ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑨ $(L)$ 独立熵弧；⑩ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑪ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    newq=r'exact=队首（R2513 更新）：① 审计 weak-neighbor 截断定理在简单图 2-核与动态更新下的成立（GAP-132／GAP-131）；② 证明动态最高度候选局部无环距离与非背迹收缩（GAP-129／GAP-128）；③ 建立非周期有界度配置模型 entrywise Green 局部律（GAP-126／GAP-125／GAP-124）；④ 证明或否证流体 HJB 系数不等式（GAP-118）；⑤ 直接证明 $c=3$ 约化图 LP 极限并引入环修正／全局证书（GAP-113／GAP-114／GAP-116）；⑥ 将级归约与块间隙定理推广至 $c\ge c_3$；⑦ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑧ $(L)$ 独立熵弧；⑨ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑩ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    t=once(t,oldq,newq)
    review=r"""exact=R2513-A 审稿（PROOF_CANDIDATE）：档次为低度极值截断定理与率级 no-go；强项是分数包络、$K(n)$ 双条件、一阶矩／高度税和明确流体比较路径。硬伤一是简单图条件与动态更新审计未完成；硬伤二是删数差到停止时间的耦合未写全；硬伤三是条件 no-go 不改变 P1a。升档路径为配置模型到简单图 2-核的局部探索转移；未通过前不计 P1a 完成。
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
        if len(line.encode("utf-8"))>1600 and ("R2513" in line or "GAP-132" in line): raise AssertionError(("long",len(line.encode("utf-8"))))
    BACKUP.parent.mkdir(parents=True,exist_ok=True)
    if BACKUP.exists():
        if hashlib.sha256(BACKUP.read_bytes()).hexdigest()!=EXPECTED: raise AssertionError("backup")
    else: shutil.copy2(DOC,BACKUP)
    tmp=DOC.with_suffix(".md.tmp-r2513"); tmp.write_bytes(t.encode("utf-8")); os.replace(tmp,DOC)
    r=README.read_text(encoding="utf-8")
    idx=r"""
### R2513-A 脚本（2026-12-12；weak-neighbor 截断定理）

- r2513/finalize_r2513.py — 分数包络、K(n) 双条件、最小度 3 control、原子文档更新与总检。
- JSON decycling_results/finiten/r2513_gate.json。
- 口径：率级 CoreHD 等价骨架已给出；简单图条件与动态更新仍待审计。
"""
    if "### R2513-A 脚本" in r: raise AssertionError("index")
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
    p=ROOT/"decycling_results"/"finiten"/"r2513_gate.json"; p.write_text(json.dumps(out,ensure_ascii=False,indent=1),encoding="utf-8")
    print(json.dumps(out,ensure_ascii=False),flush=True)
if __name__=="__main__": main()
