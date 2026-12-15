# -*- coding: utf-8 -*-
"""R2514-A driver: static envelope does not imply dynamic max-degree selection."""
import hashlib, json, os, re, shutil, subprocess, sys, time
from fractions import Fraction
from pathlib import Path
import networkx as nx
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
DOC=ROOT/"随机图去环数.md"; README=ROOT/"research"/"README.md"
BACKUP=ROOT/"logs"/"backups"/"随机图去环数_pre-r2514-20261212.md"
EXPECTED="ab9018f4842ed8e9937d56a23a121e7a7c1f66eac8e6d5825ffaafb2cb96f1e1"

def build():
    G=nx.Graph(); G.add_nodes_from(range(24))
    # Component A: degree-4 witness v=0 with four degree-2 leaves paired into triangles.
    G.add_edges_from((0,i) for i in range(1,5)); G.add_edges_from([(1,2),(3,4)])
    # Component B: K5, a residual maximum-degree-4 component with no witness.
    G.add_edges_from((i,j) for i in range(5,10) for j in range(i+1,10))
    # Component C: subdivision of K4; original vertices are degree-3 witnesses.
    orig=list(range(10,14)); sub=14; k4=list(nx.complete_graph(4).edges())
    for a,b in k4:
        G.add_edge(orig[a],sub); G.add_edge(orig[b],sub); sub+=1
    # Component D: C4, supplying degree-2 witnesses.
    G.add_edges_from((20+i,20+(i+1)%4) for i in range(4))
    return G

def static_envelope(C):
    for k in set(dict(C.degree()).values()):
        if not any(C.degree(v)==k and all(C.degree(int(u))==2 for u in C.neighbors(v)) for v in C):
            return False
    return True

def weak_sequence(G):
    H=G.copy(); seq=[]
    while True:
        C=nx.k_core(H,2)
        if C.number_of_nodes()==0: break
        scores={v:C.degree(v)-Fraction(sum(C.degree(int(u)) for u in C.neighbors(v)),C.degree(v)) for v in C}
        v=max(scores,key=scores.get); md=max(C.degree(x) for x in C)
        seq.append({"vertex":v,"degree":C.degree(v),"max_degree":md,"score":str(scores[v])})
        H.remove_node(v)
    return seq

def gates():
    G=build(); C=nx.k_core(G,2)
    if not static_envelope(C): raise AssertionError("static envelope")
    seq=weak_sequence(G)
    if seq[0]["degree"]!=4 or seq[0]["max_degree"]!=4: raise AssertionError(seq[:2])
    if seq[1]["degree"]>=seq[1]["max_degree"]: raise AssertionError(seq[:3])
    # Discriminatory controls: removing K5 or the K4 subdivision destroys the inversion.
    controls={}
    for name,remove in [("without_K5",set(range(5,10))),("without_subdivision",set(range(10,20)))]:
        H=G.copy(); H.remove_nodes_from(remove); s=weak_sequence(H)
        controls[name]={"first_two":s[:2],"has_inversion":any(r["degree"]<r["max_degree"] for r in s)}
        if controls[name]["has_inversion"]: raise AssertionError(controls[name])
    return {"graph":{"nodes":G.number_of_nodes(),"edges":G.number_of_edges(),"components":[list(c) for c in nx.connected_components(G)]},
            "static_envelope":True,"sequence":seq,"controls":controls,
            "theorem":"A graph can satisfy the static score envelope for every degree class and still make the weak-neighbor rule choose below the current maximum degree after one deletion.",
            "implication":"R2513-A's initial first-moment envelope is insufficient for its dynamic max-degree conclusion. A reservoir/depletion invariant is required; the weak-neighbor rate-level CoreHD equivalence remains open."}

def once(t,o,n):
    if t.count(o)!=1: raise AssertionError((o[:100],t.count(o)))
    return t.replace(o,n,1)

def update_docs(gate):
    raw=DOC.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=EXPECTED:
        existing=raw.decode("utf-8")
        if "[R2514-A]" not in existing: raise AssertionError("fingerprint")
        m=re.search(r"\[R2514-A\][\s\S]*?gate\+=差分=\(Δ行 ([+-]\d+), ΔB ([+-]\d+)\)",existing)
        if not m: raise AssertionError("existing diff")
        return {"lines":existing.count("\n"),"bytes":len(raw),"delta_lines":int(m.group(1)),"delta_bytes":int(m.group(2)),"sha256":hashlib.sha256(raw).hexdigest(),"idempotent":True}
    t=raw.decode("utf-8"); ol=t.count("\n"); ob=len(raw)
    status=r"""[S0.0] 当前前线
object=最新 R = R2514-A。P1a 未达成；R2513-A 的静态分数包络不推出动态最高度选择：显式 24 点图先删度 4 见证点，随后在度 4 的 $K_5$ 仍在时选择度 3 点。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；$N_K=e^{o(n)}$ 与桶级 $τ$ 为独立顶层熵／Kahn 弧。
object=R2514-A：weak-neighbor 的率级 CoreHD 等价仍需动态见证储量／耗损不变量；静态一阶矩包络只给初始存在性，不能控制后续删点。
object=已证／已否：R2513-A 静态截断骨架；R2512-A 极值包络修正；R2511-A 条件期望恒等式；R2510-A 环误差传播。
object=下一动作：① 建立动态见证储量不变量或证明 weak-neighbor 确有率级增益；② 回到 ownership LP 直接构造或 $c=3$ 约化图极限；③ 继续非周期局部律。
object=禁止把静态包络当作动态不变式；禁止把有限 weak-neighbor 增益当作率级改进；禁止把反例当作 ER 典型。
object=文档统计：__LINES__ 行、__BYTES__ B
"""
    a=t.index("[S0.0] 当前前线\n"); b=t.index("\n[S0.1] 问题、模型与记号",a); t=t[:a]+status+t[b:]
    rb=r"""[R2514-A]
object=静态分数包络到动态最高度选择的显式反例；状态 PROVED;COMPUTATIONALLY_VERIFIED。
domain=最小度 2 的 2-核；静态包络指每个度 $k$ 都有邻居全为度 2 的度 $k$ 顶点；动态性质指 weak-neighbor 每步取当前最高度。
exact=(i) 构造（PROVED）：24 点图由四块组成—度 4 点 0 带四个度 2 叶并两两成三角；$K_5$；$K_4$ 的细分图（原点度 3、细分点度 2）；$C_4$。
exact=(ii) 静态包络（PROVED）：度 4 由点 0 见证，度 3 由 $K_4$ 细分原点见证，度 2 由 $C_4$ 见证；故初始每个度类均达到分数上界 $k-2$。
exact=(iii) 动态反例（PROVED）：weak-neighbor 首先删除唯一的度 4 见证点 0（分数 2）；该块剥空后，$K_5$ 仍保持最大度 4，但 $K_4$ 细分图中的度 3 见证点分数为 1，高于 $K_5$ 的分数 0，于是第二步选择度 3。
exact=(iv) 判别 control（COMPUTATIONALLY_VERIFIED）：删去 $K_5$ 或删去 $K_4$ 细分块均不再出现度逆；反例依赖“最大度非见证块”与“次高度见证块”的同时存在。
exact=(v) 推论（PROVED）：R2513-A 的初始一阶矩包络不足以证明动态最高度选择；必须增加见证储量／耗损不变量。weak-neighbor 的率级 CoreHD 等价仍为开放问题。
residual=尚缺动态见证储量不变量；尚未判定 weak-neighbor 在 ER 上是否有真实率级增益；P1a 窗口未变。
gate=research/r2514/finalize_r2514.py；research/r2514/static_dynamic_probe.py；research/r2514/witness_fluid_probe.py；research/r2514/witness_hybrid_probe.py；decycling_results/finiten/r2514_static_dynamic_counterexample.json；decycling_results/finiten/r2514_gate.json；显式图静态包络、动态序列、去块 control。
relation=否证 R2513-A 的静态到动态推断，把 weak-neighbor 率级问题精确化为动态见证储量／耗损，而不是继续扩充初始一阶矩。
gate+=差分=(Δ行 __DL__, ΔB __DB__)
"""
    t=once(t,"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n","\n"+rb+"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n")
    gap=r"""exact+=GAP-133（R2514-A）：静态分数包络不推出动态最高度选择；weak-neighbor 需动态见证储量／耗损不变量，率级 CoreHD 等价尚未证明。
"""
    t=once(t,"\n[S10.4] 统一障碍\n","\n"+gap+"\n[S10.4] 统一障碍\n")
    oldq=r'exact=队首（R2513 更新）：① 审计 weak-neighbor 截断定理在简单图 2-核与动态更新下的成立（GAP-132／GAP-131）；② 证明动态最高度候选局部无环距离与非背迹收缩（GAP-129／GAP-128）；③ 建立非周期有界度配置模型 entrywise Green 局部律（GAP-126／GAP-125／GAP-124）；④ 证明或否证流体 HJB 系数不等式（GAP-118）；⑤ 直接证明 $c=3$ 约化图 LP 极限并引入环修正／全局证书（GAP-113／GAP-114／GAP-116）；⑥ 将级归约与块间隙定理推广至 $c\ge c_3$；⑦ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑧ $(L)$ 独立熵弧；⑨ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑩ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    newq=r'exact=队首（R2514 更新）：① 建立 weak-neighbor 动态见证储量／耗损不变量或找到率级增益（GAP-133／GAP-132）；② 证明动态最高度候选局部无环距离与非背迹收缩（GAP-129／GAP-128）；③ 建立非周期有界度配置模型 entrywise Green 局部律（GAP-126／GAP-125／GAP-124）；④ 证明或否证流体 HJB 系数不等式（GAP-118）；⑤ 直接证明 $c=3$ 约化图 LP 极限并引入环修正／全局证书（GAP-113／GAP-114／GAP-116）；⑥ 将级归约与块间隙定理推广至 $c\ge c_3$；⑦ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑧ $(L)$ 独立熵弧；⑨ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑩ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    t=once(t,oldq,newq)
    review=r"""exact=R2514-A 审稿（PROVED）：档次为显式动态反例；强项是四块构造、静态包络精确验证、两步度逆和去块 control。硬伤一是反例非 ER 典型；硬伤二是未判定 weak-neighbor 的率级增益；硬伤三是动态储量不变量尚未形式化。升档路径为见证储量的流体方程或 ER 动态局部探索；未通过前不计 P1a 完成。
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
        if len(line.encode("utf-8"))>1600 and ("R2514" in line or "GAP-133" in line): raise AssertionError(("long",len(line.encode("utf-8"))))
    BACKUP.parent.mkdir(parents=True,exist_ok=True)
    if BACKUP.exists():
        if hashlib.sha256(BACKUP.read_bytes()).hexdigest()!=EXPECTED: raise AssertionError("backup")
    else: shutil.copy2(DOC,BACKUP)
    tmp=DOC.with_suffix(".md.tmp-r2514"); tmp.write_bytes(t.encode("utf-8")); os.replace(tmp,DOC)
    r=README.read_text(encoding="utf-8")
    idx=r"""
### R2514-A 脚本（2026-12-12；静态包络动态反例）

- r2514/static_dynamic_probe.py — 图集／随机图静态包络与动态度逆筛查。
- r2514/witness_fluid_probe.py — 见证删除流体理想化。
- r2514/witness_hybrid_probe.py — 见证阶段加 CoreHD 回退。
- r2514/finalize_r2514.py — 24 点显式反例、去块 control、原子文档更新与总检。
- JSON decycling_results/finiten/r2514_static_dynamic_counterexample.json、r2514_gate.json。
- 口径：静态包络不推出动态最高度；weak-neighbor 率级收益待判定。
"""
    if "### R2514-A 脚本" in r: raise AssertionError("index")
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
    p=ROOT/"decycling_results"/"finiten"/"r2514_gate.json"; p.write_text(json.dumps(out,ensure_ascii=False,indent=1),encoding="utf-8")
    print(json.dumps(out,ensure_ascii=False),flush=True)
if __name__=="__main__": main()
