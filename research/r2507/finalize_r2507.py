# -*- coding: utf-8 -*-
"""R2507-A driver: random-lift local law transfer and nonperiodic ER gap."""
import hashlib, json, os, re, shutil, subprocess, sys, time
from pathlib import Path
import sympy as sp
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
DOC=ROOT/"随机图去环数.md"; README=ROOT/"research"/"README.md"
BACKUP=ROOT/"logs"/"backups"/"随机图去环数_pre-r2507-20261212.md"
EXPECTED="0738769245e2add9b82727c59eac7829bf80a5ac9426ea8f53a94e38d9453c44"

def gates():
    N,D,C=sp.symbols("N D C",positive=True)
    green=C*sp.log(N)**C/sp.sqrt(N)
    response=sp.simplify(green/sp.sqrt(D))
    rng=1/(sp.sqrt(N)*sp.sqrt(D))
    bias=sp.simplify(2*rng/response)
    target=2/(C*sp.log(N)**C)
    if sp.simplify(bias-target)!=0: raise AssertionError((bias,target))
    # Wrong control: a nondecaying Green function scale does not give spectral balance.
    wrong=sp.simplify(2*rng/(C/sp.sqrt(D)))
    if wrong==target: raise AssertionError("control")
    return {"green_scale":str(green),"localized_response":str(response),"selection_bias":str(bias),
            "wrong_green_control":str(wrong),
            "verified_literature":"Huang-Xu, arXiv:2610.37463, abstract: quantitative local law for random N-lifts of a fixed finite connected simple base graph with minimum degree at least three; entrywise Green estimates down to (log N)^C/N and eigenvector delocalization (log N)^C/sqrt(N) away from singular energies.",
            "transfer":"At the principal spectral parameter, the random-lift Green estimate supplies the localized response missing in R2505-A; combined with the R2504-A range target it gives spectral balance on random lifts.",
            "er_gap":"The ER 2-core has a nonperiodic Poisson-Galton-Watson local limit, not the universal cover of a fixed finite base graph. The targeted search found no configuration-model local law with the required entrywise Green estimates."}

def once(t,o,n):
    if t.count(o)!=1: raise AssertionError((o[:100],t.count(o)))
    return t.replace(o,n,1)

def update_docs(gate):
    raw=DOC.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=EXPECTED:
        existing=raw.decode("utf-8")
        if "[R2507-A]" not in existing: raise AssertionError("fingerprint")
        m=re.search(r"\[R2507-A\][\s\S]*?gate\+=差分=\(Δ行 ([+-]\d+), ΔB ([+-]\d+)\)",existing)
        if not m: raise AssertionError("existing diff")
        return {"lines":existing.count("\n"),"bytes":len(raw),"delta_lines":int(m.group(1)),"delta_bytes":int(m.group(2)),"sha256":hashlib.sha256(raw).hexdigest(),"idempotent":True}
    t=raw.decode("utf-8"); ol=t.count("\n"); ob=len(raw)
    status=r"""[S0.0] 当前前线
object=最新 R = R2507-A。P1a 未达成；随机提升的局部律定理可补 R2505-A 的局域 Green 函数输入，但它只覆盖固定有限基图的提升，不覆盖 ER 2-核的非周期 Poisson–Galton–Watson 局部极限。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；$N_K=e^{o(n)}$ 与桶级 $τ$ 为独立顶层熵／Kahn 弧。
object=R2507-A：Huang–Xu arXiv:2610.37463 的 $(\log N)^C/\sqrt N$ Green／离域尺度经转移给谱偏差 $O_p((\log N)^{-C})$；非周期配置模型局部律仍是精确缺口。
object=已证／已否：R2506-A 截断税与文献边界；R2505-A 扰动预算；R2504-A 自然尺度；R2503-A 选择偏差。
object=下一动作：① 建立非周期有界度配置模型的 entrywise Green 局部律；② 证明谱分数范围尺度；③ 回到 $c=3$ 约化图 LP 极限。
object=禁止把随机提升定理直接用于 ER；禁止把固定基图的周期 universal cover 当作 Poisson 树；禁止把转移格式当作数学结论已迁移。
object=文档统计：__LINES__ 行、__BYTES__ B
"""
    a=t.index("[S0.0] 当前前线\n"); b=t.index("\n[S0.1] 问题、模型与记号",a); t=t[:a]+status+t[b:]
    rb=r"""[R2507-A]
object=随机提升局部律的谱平衡转移与 ER 非周期局部律缺口；状态 PROOF_CANDIDATE;COMPUTATIONALLY_VERIFIED。
domain=固定有限连通简单基图 $\mathcal H$（最小度 $\ge3$）的随机 $N$-提升；对照 ER 2-核的非周期局部极限。
exact=(i) 文献核实（PROVED-归属）：Huang–Xu, arXiv:2610.37463 摘要确述：随机提升在 universal-cover 谱的奇异能之外有到 $(\log N)^C/N$ 尺度的 entrywise Green 估计，并给 $(\log N)^C/\sqrt N$ 特征向量离域；定理域是固定有限基图提升。
exact=(ii) 转移尺度（PROVED-代数）：若主谱参数处 Green 估计为 $G_N\le C(\log N)^C/\sqrt N$，则 R2505-A 的局部分数响应为 $O_p(\sqrt{\Delta}(\log N)^C/(\gamma\sqrt N))$；配合 R2504-A 范围 $O_p(N^{-1/2}\Delta^{-1/2})$，选择偏差至多 $O_p((\log N)^{-C})$。
exact=(iii) 随机提升结论（PROOF_CANDIDATE）：(ii) 给随机提升上的谱平衡条件；若分数范围尺度成立，则谱删除在该模型无率级收益。这验证转移骨架，但不给 ER 结论。
exact=(iv) ER 缺口（PROVED-逻辑）：ER 2-核的局部极限是非周期 Poisson–Galton–Watson 树，不是固定有限基图的 universal cover；随机提升定理不能直接套用。定向检索未找到具有所需 entrywise Green 估计的非周期配置模型定理。
exact=(v) 判别 control（COMPUTATIONALLY_VERIFIED）：sympy 验证 Green 尺度与范围尺度联合偏差；错误 Green 尺度 control 不给消失界。
residual=尚缺非周期有界度配置模型局部律；尚缺 ER 谱分数范围集中；随机提升结果只作跨模型验证；P1a 窗口未变。
gate=research/r2507/finalize_r2507.py；decycling_results/finiten/r2507_gate.json；sympy 转移尺度与错尺度 control；文献 arXiv:2610.37463 摘要／定理域核对。
relation=把 GAP-124／GAP-125 精确化：随机提升的 Green 函数输入已核实，但 ER 需要非周期配置模型版本；转移格式与数学结论分开登记。
gate+=差分=(Δ行 __DL__, ΔB __DB__)
"""
    t=once(t,"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n","\n"+rb+"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n")
    gap=r"""exact+=GAP-126（R2507-A）：随机提升局部律可补谱平衡的 Green 函数输入，但 ER 2-核需要非周期配置模型版本；固定有限基图定理不可直接迁移。
"""
    t=once(t,"\n[S10.4] 统一障碍\n","\n"+gap+"\n[S10.4] 统一障碍\n")
    oldq=r'exact=队首（R2506 更新）：① 建立有界度不规则 2-核归一化邻接局部律／离域（GAP-125／GAP-124）；② 证明谱分数范围 $O_p(n^{-1/2}\Delta^{-1/2})$（GAP-123／GAP-122）；③ 证明或否证流体 HJB 系数不等式（GAP-118）；④ 建立自由端口块计数／税（GAP-111）；⑤ 直接证明 $c=3$ 约化图 LP 极限并引入环修正／全局证书（GAP-113／GAP-114／GAP-116）；⑥ 将级归约与块间隙定理推广至 $c\ge c_3$；⑦ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑧ $(L)$ 独立熵弧；⑨ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑩ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    newq=r'exact=队首（R2507 更新）：① 建立非周期有界度配置模型 entrywise Green 局部律（GAP-126／GAP-125／GAP-124）；② 证明谱分数范围 $O_p(n^{-1/2}\Delta^{-1/2})$（GAP-123／GAP-122）；③ 证明或否证流体 HJB 系数不等式（GAP-118）；④ 建立自由端口块计数／税（GAP-111）；⑤ 直接证明 $c=3$ 约化图 LP 极限并引入环修正／全局证书（GAP-113／GAP-114／GAP-116）；⑥ 将级归约与块间隙定理推广至 $c\ge c_3$；⑦ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑧ $(L)$ 独立熵弧；⑨ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑩ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    t=once(t,oldq,newq)
    review=r"""exact=R2507-A 审稿（PROOF_CANDIDATE）：档次为局部律文献转移与精确模型边界；强项是 Green 尺度代数、随机提升定理域核实和 ER 非周期缺口的明确表述。硬伤一是非周期配置模型局部律未证；硬伤二是谱分数范围仍未证；硬伤三是跨模型验证不改变 P1a。升档路径为把随机提升的 resampling／Green 函数技术推广到多类型 Galton–Watson 配置模型；未通过前不计 P1a 完成。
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
        if len(line.encode("utf-8"))>1600 and ("R2507" in line or "GAP-126" in line): raise AssertionError(("long",len(line.encode("utf-8"))))
    BACKUP.parent.mkdir(parents=True,exist_ok=True)
    if BACKUP.exists():
        if hashlib.sha256(BACKUP.read_bytes()).hexdigest()!=EXPECTED: raise AssertionError("backup")
    else: shutil.copy2(DOC,BACKUP)
    tmp=DOC.with_suffix(".md.tmp-r2507"); tmp.write_bytes(t.encode("utf-8")); os.replace(tmp,DOC)
    r=README.read_text(encoding="utf-8")
    idx=r"""
### R2507-A 脚本（2026-12-12；随机提升局部律转移）

- r2507/finalize_r2507.py — Green 函数转移尺度、错尺度 control、原子文档更新与总检。
- JSON decycling_results/finiten/r2507_gate.json。
- 口径：随机提升定理不直接覆盖 ER；非周期配置模型局部律仍开放。
"""
    if "### R2507-A 脚本" in r: raise AssertionError("index")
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
    p=ROOT/"decycling_results"/"finiten"/"r2507_gate.json"; p.write_text(json.dumps(out,ensure_ascii=False,indent=1),encoding="utf-8")
    print(json.dumps(out,ensure_ascii=False),flush=True)
if __name__=="__main__": main()
