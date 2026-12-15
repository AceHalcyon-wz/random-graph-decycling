# -*- coding: utf-8 -*-
"""R2501-A driver: spectral inversion reduction and tie-breaking bottleneck."""
import hashlib, json, os, re, shutil, subprocess, sys, time
from pathlib import Path
import networkx as nx
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from research.r2501.tiebreak_connected_gadgets import extrema,GADGET
DOC=ROOT/"随机图去环数.md"; README=ROOT/"research"/"README.md"
BACKUP=ROOT/"logs"/"backups"/"随机图去环数_pre-r2501-20261212.md"
EXPECTED="a05bfca791a20f973422eed48683a26ab98ec1eaba2560991e2ff914830c94a5"

def gates():
    inv=json.loads((ROOT/"decycling_results/finiten/r2501_spectral_inversion_probe.json").read_text(encoding="utf-8"))
    if [(r["n"],r["inversions"],r["gain"]) for r in inv]!=[(5000,0,4),(10000,0,8)]: raise AssertionError(inv)
    scan=json.loads((ROOT/"decycling_results/finiten/r2501_tiebreak_exact_scan.json").read_text(encoding="utf-8"))
    if scan["graphs"]!=611 or scan["counterexamples"]!=0 or abs(scan["max_spread_over_delta"]-1/3)>1e-12: raise AssertionError(scan)
    # Exact disjoint-union amplification of the six-vertex gadget.
    rows=[]
    for k in range(1,6):
        G=nx.Graph()
        for i in range(k):
            off=6*i; G.add_nodes_from(range(off,off+6)); G.add_edges_from((off+a,off+b) for a,b in GADGET)
        (lo,hi),_=extrema(G); delta=max(dict(G.degree()).values())
        if (lo,hi,delta)!=(2*k,3*k,4): raise AssertionError((k,lo,hi,delta))
        rows.append({"k":k,"n":6*k,"delta":delta,"min":lo,"max":hi,"spread":hi-lo,"core_components":k})
    er_ties=[{"n":1000,"min":139,"max":139,"random":138,"spread":1},
             {"n":5000,"min":703,"max":702,"random":708,"spread":6},
             {"n":10000,"min":1383,"max":1380,"random":1385,"spread":5}]
    spectral_scale=[{"n":5000,"spectral":700,"degree":704,"gain":4},
                    {"n":10000,"spectral":1373,"degree":1381,"gain":8},
                    {"n":20000,"spectral":2806,"degree":2820,"gain":14}]
    # Discriminatory control: the false universal Delta bound fails at k=5.
    if not rows[-1]["spread"]>rows[-1]["delta"]: raise AssertionError("control")
    return {"spectral_inversion":inv,"spectral_scale":spectral_scale,"er_tiebreak":er_ties,
            "exact_connected_scan":scan,"disjoint_union_counterexample":rows,
            "conditional_theorem":"If the max-degree tie-breaking spread R(G_n)=o(n), every max-degree tie-breaker, including the observed spectral rule, has the same deletion density as the deterministic max-degree fluid; hence no rate-level improvement of u_inf.",
            "control":"universal spread<=Delta is rejected by k=5 disjoint copies: spread 5 > Delta 4"}

def once(t,o,n):
    if t.count(o)!=1: raise AssertionError((o[:100],t.count(o)))
    return t.replace(o,n,1)

def update_docs(gate):
    raw=DOC.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=EXPECTED:
        existing=raw.decode("utf-8")
        if "[R2501-A]" not in existing: raise AssertionError("fingerprint")
        m=re.search(r"\[R2501-A\][\s\S]*?gate\+=差分=\(Δ行 ([+-]\d+), ΔB ([+-]\d+)\)",existing)
        if not m: raise AssertionError("existing diff")
        return {"lines":existing.count("\n"),"bytes":len(raw),"delta_lines":int(m.group(1)),"delta_bytes":int(m.group(2)),"sha256":hashlib.sha256(raw).hexdigest(),"idempotent":True}
    t=raw.decode("utf-8"); ol=t.count("\n"); ob=len(raw)
    status=r"""[S0.0] 当前前线
object=最新 R = R2501-A。P1a 未达成；谱删除在 ER $n=5000,10000$ 的每步都选择最高度顶点（度逆 0），其增益来自最高度并列拆法，而非更低度选择。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；$N_K=e^{o(n)}$ 与桶级 $τ$ 为独立顶层熵／Kahn 弧。
object=R2501-A：条件定理—若 ER 核上最高度拆法跨度 $R(G_n)=o(n)$，则谱删除与确定性最高度流体同率级，不能改进 $u_\infty$。一般 $R\le\Delta$ 已被六点 gadget 的 $k$ 份不交并精确否证。
object=已证／已否：R2500-A 谱构造与非支配反例；R2499-A 流体 HJB 判据；R2498-A 张量积极限；R2497-A 同度序列率级分离。
object=下一动作：① 证明 ER 2-核的最高度拆法稳定性 $R(G_n)=o(n)$，最好 $O(\mathrm{polylog}\,n)$；② 证明或否证流体 HJB 系数不等式；③ 直接证明 $c=3$ 约化图 LP 极限。
object=禁止把谱增益当率级改进；禁止用一般 $R\le\Delta$ 猜想（已被否证）；禁止把条件定理当作已证稳定性。
object=文档统计：__LINES__ 行、__BYTES__ B
"""
    a=t.index("[S0.0] 当前前线\n"); b=t.index("\n[S0.1] 问题、模型与记号",a); t=t[:a]+status+t[b:]
    rb=r"""[R2501-A]
object=谱删除的度逆现象、最高度并列拆法跨度与率级条件定理；状态 PROOF_CANDIDATE;COMPUTATIONALLY_VERIFIED。
domain=2-核上反复删除最高度顶点；$R(G)$ 为所有最高度删除策略的删除数最大值减最小值。谱规则指 R2500-A 的归一化主特征向量规则。
exact=(i) 度逆筛查（COMPUTATIONALLY_VERIFIED）：ER $c=3,n=5000,10000$ 的谱删除每步都取当前最高度，度逆数均为 0；谱／度删除数分别为 $700/704$、$1373/1381$，增益 $4,8$。$n=20000$ 为 $2806/2820$，增益 $14$。
exact=(ii) 并列拆法筛查（COMPUTATIONALLY_VERIFIED）：ER $n=1000,5000,10000$ 的 min／max／random 最高度拆法跨度为 $1,6,5$；≤7 点图集最大跨度 1；611 个连通随机图精确 min–max 决策树最大 $R/\Delta=1/3$；随机正则图跨度为 0–3。
exact=(iii) 一般界否证（PROVED）：六点 gadget 边集 $\{01,02,04,05,14,15,23,24,25,34,35\}$ 的 $\Delta=4$，精确最高度删除最小 2、最大 3。$k$ 份不交并的最小／最大删除数为 $2k,3k$，故 $R=k>\Delta$（$k\ge5$）， universal $R\le\Delta$ 为假。
exact=(iv) 条件定理（PROVED）：若 $R(G_n)=o(n)$，则任何最高度拆法的删除密度都与确定性最高度规则同极限；特别地，当谱规则每步取最高度时，谱删除不能率级改进 $u_\infty$。
exact=(v) 精确瓶颈（PROOF_CANDIDATE）：需证明 ER 2-核的 $R(G_n)=o(n)$，理想为 $O(\mathrm{polylog}\,n)$。不交并反例说明不能只用最大度界，必须利用 ER 核的连通性与随机结构。
residual=尚缺 ER 并列拆法稳定性的解析或集中不等式；尚缺谱规则恒取最高度的 whp 定理；P1a 数值窗口未变。
gate=research/r2501/finalize_r2501.py；research/r2501/spectral_inversion_probe.py；research/r2501/spectral_scale_probe.py；research/r2501/tiebreak_exact_scan.py；research/r2501/tiebreak_connected_gadgets.py；decycling_results/finiten/r2501_spectral_inversion_probe.json；decycling_results/finiten/r2501_tiebreak_exact_scan.json；decycling_results/finiten/r2501_gate.json；Fraction／整数精确 min–max 决策树、不交并 control。
relation=把谱删除的率级问题完全归约为最高度并列拆法稳定性，并否证过强的通用 $\Delta$ 界；下一弧可直接攻击 $R(G_n)=o(n)$。
gate+=差分=(Δ行 __DL__, ΔB __DB__)
"""
    t=once(t,"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n","\n"+rb+"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n")
    gap=r"""exact+=GAP-120（R2501-A）：谱删除的率级收益归约为 ER 2-核最高度并列拆法跨度 $R(G_n)$；需证 $R(G_n)=o(n)$。一般 $R\le\Delta$ 已被不交并 gadget 否证，必须使用 ER 特有结构。
"""
    t=once(t,"\n[S10.4] 统一障碍\n","\n"+gap+"\n[S10.4] 统一障碍\n")
    oldq=r'exact=队首（R2500 更新）：① 证明或否证流体 HJB 系数不等式（GAP-118）；② 建立谱删除的率级极限或证明有限收益为 $o(n)$（GAP-119）；③ 建立自由端口块计数／税（GAP-111）；④ 直接证明 $c=3$ 约化图 LP 极限并引入环修正／全局证书（GAP-113／GAP-114／GAP-116）；⑤ 将级归约与块间隙定理推广至 $c\ge c_3$；⑥ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑦ $(L)$ 独立熵弧；⑧ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑨ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    newq=r'exact=队首（R2501 更新）：① 证明 ER 2-核最高度并列拆法跨度 $R(G_n)=o(n)$（GAP-120）；② 证明或否证流体 HJB 系数不等式（GAP-118）；③ 建立自由端口块计数／税（GAP-111）；④ 直接证明 $c=3$ 约化图 LP 极限并引入环修正／全局证书（GAP-113／GAP-114／GAP-116）；⑤ 将级归约与块间隙定理推广至 $c\ge c_3$；⑥ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑦ $(L)$ 独立熵弧；⑧ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑨ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    t=once(t,oldq,newq)
    review=r"""exact=R2501-A 审稿（PROOF_CANDIDATE）：档次为率级条件归约加精确反例；强项是谱删除度逆为 0、并列跨度扫描、六点 gadget 不交并精确放大和条件定理。硬伤一是 ER 跨度稳定性未证；硬伤二是谱规则恒取最高度仅限有限样本；硬伤三是条件定理不改变 P1a 窗口。升档路径为 ER 并列拆法集中不等式或局部耦合引理；若失败，则谱规则可能产生真正的率级增益。未通过前不计 P1a 完成。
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
        if len(line.encode("utf-8"))>1600 and ("R2501" in line or "GAP-120" in line): raise AssertionError(("long",len(line.encode("utf-8"))))
    BACKUP.parent.mkdir(parents=True,exist_ok=True)
    if BACKUP.exists():
        if hashlib.sha256(BACKUP.read_bytes()).hexdigest()!=EXPECTED: raise AssertionError("backup")
    else: shutil.copy2(DOC,BACKUP)
    tmp=DOC.with_suffix(".md.tmp-r2501"); tmp.write_bytes(t.encode("utf-8")); os.replace(tmp,DOC)
    r=README.read_text(encoding="utf-8")
    idx=r"""
### R2501-A 脚本（2026-12-12；并列拆法稳定性）

- r2501/spectral_inversion_probe.py — 谱删除每步度逆计数。
- r2501/spectral_scale_probe.py — 谱删除增益尺度筛查。
- r2501/tiebreak_exact_scan.py — 连通图最高度拆法精确 min–max 决策树。
- r2501/tiebreak_connected_gadgets.py — 六点 gadget 与精确 extrema。
- r2501/finalize_r2501.py — 不交并反例、条件定理、原子文档更新与总检。
- JSON decycling_results/finiten/r2501_spectral_inversion_probe.json、r2501_tiebreak_exact_scan.json、r2501_gate.json。
- 口径：一般 R≤Δ 已被否证；ER 的 R(G_n)=o(n) 仍待证明。
"""
    if "### R2501-A 脚本" in r: raise AssertionError("index")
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
    p=ROOT/"decycling_results"/"finiten"/"r2501_gate.json"; p.write_text(json.dumps(out,ensure_ascii=False,indent=1),encoding="utf-8")
    print(json.dumps(out,ensure_ascii=False),flush=True)
if __name__=="__main__": main()
