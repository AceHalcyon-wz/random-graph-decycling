# -*- coding: utf-8 -*-
"""R2504-A driver: scaled spectral balance conditions and atomic docs."""
import hashlib, json, os, re, shutil, subprocess, sys, time
from pathlib import Path
import sympy as sp
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
DOC=ROOT/"随机图去环数.md"; README=ROOT/"research"/"README.md"
BACKUP=ROOT/"logs"/"backups"/"随机图去环数_pre-r2504-20261212.md"
EXPECTED="748673b07dff757c297505e103d3de734271657f508e3408e57529603979ca68"

def gates():
    probe=json.loads((ROOT/"decycling_results/finiten/r2504_spectral_scale_condition.json").read_text(encoding="utf-8"))
    if [r["n"] for r in probe]!=[1000,5000,10000]: raise AssertionError(probe)
    for r in probe:
        if r["mean_scaled_range"]>0.2 or r["mean_scaled_L"]>0.2 or r["max_scaled_range"]>0.2 or r["max_scaled_L"]>0.2:
            raise AssertionError(r)
    n,D,C=sp.symbols("n D C",positive=True)
    rng=C/(sp.sqrt(n)*sp.sqrt(D)); lip=C*sp.sqrt(D)/sp.sqrt(n)
    bias=sp.simplify(2*rng/lip)
    if bias!=2/D: raise AssertionError(bias)
    # Wrong exponents do not give a vanishing selection-bias bound.
    wrong=sp.simplify(2*(C/sp.sqrt(n))/(C*sp.sqrt(D)/sp.sqrt(n)))
    if wrong==2/n: raise AssertionError("control")
    return {"probe":probe,"scaled_bias":str(bias),"wrong_scaling_control":str(wrong),
            "natural_targets":["score range O_p(n^(-1/2) Delta^(-1/2))","neighbor-law Lipschitz constant O_p(n^(-1/2) Delta^(1/2))"],
            "conditional_consequence":"The two natural targets give selection bias O_p(1/Delta), hence spectral balance and no rate-level improvement of u_inf."}

def once(t,o,n):
    if t.count(o)!=1: raise AssertionError((o[:100],t.count(o)))
    return t.replace(o,n,1)

def update_docs(gate):
    raw=DOC.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=EXPECTED:
        existing=raw.decode("utf-8")
        if "[R2504-A]" not in existing: raise AssertionError("fingerprint")
        m=re.search(r"\[R2504-A\][\s\S]*?gate\+=差分=\(Δ行 ([+-]\d+), ΔB ([+-]\d+)\)",existing)
        if not m: raise AssertionError("existing diff")
        return {"lines":existing.count("\n"),"bytes":len(raw),"delta_lines":int(m.group(1)),"delta_bytes":int(m.group(2)),"sha256":hashlib.sha256(raw).hexdigest(),"idempotent":True}
    t=raw.decode("utf-8"); ol=t.count("\n"); ob=len(raw)
    status=r"""[S0.0] 当前前线
object=最新 R = R2504-A。P1a 未达成；谱平衡的两条估计已改为自然尺度：分数范围 $O_p(n^{-1/2}\Delta^{-1/2})$、邻居律 Lipschitz 常数 $O_p(n^{-1/2}\Delta^{1/2})$，联合给选择偏差 $O_p(\Delta^{-1})$。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；$N_K=e^{o(n)}$ 与桶级 $τ$ 为独立顶层熵／Kahn 弧。
object=R2504-A：ER $n=1000,5000,10000$ 的实际谱轨迹上，缩放范围均值 $0.0122,0.0102,0.00916$，缩放 Lipschitz 均值 $0.0113,0.00969,0.00903$；支持自然尺度但非证明。
object=已证／已否：R2503-A 选择偏差引理；R2502-A 平衡扩展；R2501-A 并列跨度反例；R2500-A 谱构造。
object=下一动作：① 用空腔平均与谱隙扰动证明上述两条尺度；② 证明或否证流体 HJB 系数不等式；③ 直接证明 $c=3$ 约化图 LP 极限。
object=禁止把有限缩放均值当作集中定理；禁止混用未缩放与已缩放常数；禁止把 $O_p(\Delta^{-1})$ 偏差当作已证。
object=文档统计：__LINES__ 行、__BYTES__ B
"""
    a=t.index("[S0.0] 当前前线\n"); b=t.index("\n[S0.1] 问题、模型与记号",a); t=t[:a]+status+t[b:]
    rb=r"""[R2504-A]
object=谱平衡的自然尺度、缩放选择偏差与 ER 轨迹筛查；状态 PROOF_CANDIDATE;COMPUTATIONALLY_VERIFIED。
domain=ER 2-核当前顶点数 $n$、最大度 $\Delta$；最高度候选的归一化主特征向量分数 $s$ 与邻居度律 $\nu$。
exact=(i) 自然尺度（PROOF_CANDIDATE）：候选分数范围目标 $O_p(n^{-1/2}\Delta^{-1/2})$，分数对邻居度 TV 的 Lipschitz 常数目标 $O_p(n^{-1/2}\Delta^{1/2})$。前者来自 $\Delta$ 个空腔消息的平均，后者来自归一化边权扰动。
exact=(ii) 缩放偏差（PROVED-代数）：若范围 $\le C n^{-1/2}\Delta^{-1/2}$、Lipschitz 常数 $\le C n^{-1/2}\Delta^{1/2}$，则 R2503-A 给偏差 $\le 2C^2/\Delta$。错误尺度 control 不给消失界。
exact=(iii) ER 筛查（COMPUTATIONALLY_VERIFIED）：$n=1000,5000,10000$ 的缩放范围均值 $0.01216,0.01023,0.00916$，缩放 Lipschitz 均值 $0.01131,0.00969,0.00903$；所有最大值小于 $0.13$。
exact=(iv) 条件结论（PROVED-归约）：两条自然尺度若成立，则谱拆法满足 R2502-A 平衡条件，$R(G_n)=o(n)$，谱删除不能率级改进 $u_\infty$。
residual=尚缺空腔消息统一集中与归一化邻接谱隙扰动的严格证明；有限缩放筛查只支持尺度选择；P1a 窗口未变。
gate=research/r2504/finalize_r2504.py；research/r2504/spectral_scale_condition_probe.py；decycling_results/finiten/r2504_spectral_scale_condition.json；decycling_results/finiten/r2504_gate.json；sympy 缩放偏差与错尺度 control。
relation=把 R2503-A 的未缩放靶子替换为与度、样本量相配的自然尺度，联合偏差降至 $O_p(\Delta^{-1})$。
gate+=差分=(Δ行 __DL__, ΔB __DB__)
"""
    t=once(t,"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n","\n"+rb+"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n")
    gap=r"""exact+=GAP-123（R2504-A）：谱平衡已缩为自然尺度估计 $n^{-1/2}\Delta^{-1/2}$ 与 $n^{-1/2}\Delta^{1/2}$；联合给 $O_p(\Delta^{-1})$ 偏差，但两条集中／扰动引理尚未证明。
"""
    t=once(t,"\n[S10.4] 统一障碍\n","\n"+gap+"\n[S10.4] 统一障碍\n")
    oldq=r'exact=队首（R2503 更新）：① 证明最高度候选谱分数范围 $o_p(1)$ 与邻居律 Lipschitz 界（GAP-122）；② 证明或否证流体 HJB 系数不等式（GAP-118）；③ 建立自由端口块计数／税（GAP-111）；④ 直接证明 $c=3$ 约化图 LP 极限并引入环修正／全局证书（GAP-113／GAP-114／GAP-116）；⑤ 将级归约与块间隙定理推广至 $c\ge c_3$；⑥ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑦ $(L)$ 独立熵弧；⑧ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑨ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    newq=r'exact=队首（R2504 更新）：① 证明谱分数范围 $O_p(n^{-1/2}\Delta^{-1/2})$ 与 Lipschitz $O_p(n^{-1/2}\Delta^{1/2})$（GAP-123／GAP-122）；② 证明或否证流体 HJB 系数不等式（GAP-118）；③ 建立自由端口块计数／税（GAP-111）；④ 直接证明 $c=3$ 约化图 LP 极限并引入环修正／全局证书（GAP-113／GAP-114／GAP-116）；⑤ 将级归约与块间隙定理推广至 $c\ge c_3$；⑥ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑦ $(L)$ 独立熵弧；⑧ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑨ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    t=once(t,oldq,newq)
    review=r"""exact=R2504-A 审稿（PROOF_CANDIDATE）：档次为谱估计尺度精化加 ER 实例筛查；强项是自然尺度、$O_p(\Delta^{-1})$ 联合偏差、错尺度 control 与三档稳定缩放均值。硬伤一是两条解析估计未证；硬伤二是谱隙与空腔消息方差的上界未核；硬伤三是条件 no-go 不改变 P1a。升档路径为统一空腔集中与 Davis–Kahan 型扰动引理；未通过前不计 P1a 完成。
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
        if len(line.encode("utf-8"))>1600 and ("R2504" in line or "GAP-123" in line): raise AssertionError(("long",len(line.encode("utf-8"))))
    BACKUP.parent.mkdir(parents=True,exist_ok=True)
    if BACKUP.exists():
        if hashlib.sha256(BACKUP.read_bytes()).hexdigest()!=EXPECTED: raise AssertionError("backup")
    else: shutil.copy2(DOC,BACKUP)
    tmp=DOC.with_suffix(".md.tmp-r2504"); tmp.write_bytes(t.encode("utf-8")); os.replace(tmp,DOC)
    r=README.read_text(encoding="utf-8")
    idx=r"""
### R2504-A 脚本（2026-12-12；谱平衡自然尺度）

- r2504/spectral_scale_condition_probe.py — 实际谱轨迹的缩放范围与 Lipschitz 筛查。
- r2504/finalize_r2504.py — sympy 缩放偏差、错尺度 control、原子文档更新与总检。
- JSON decycling_results/finiten/r2504_spectral_scale_condition.json、r2504_gate.json。
- 口径：自然尺度有有限支持；统一集中与谱隙扰动引理尚未证明。
"""
    if "### R2504-A 脚本" in r: raise AssertionError("index")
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
    p=ROOT/"decycling_results"/"finiten"/"r2504_gate.json"; p.write_text(json.dumps(out,ensure_ascii=False,indent=1),encoding="utf-8")
    print(json.dumps(out,ensure_ascii=False),flush=True)
if __name__=="__main__": main()
