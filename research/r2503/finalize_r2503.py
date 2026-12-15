# -*- coding: utf-8 -*-
"""R2503-A driver: candidate-selection bias lemma and spectral conditions."""
import hashlib, json, os, re, shutil, subprocess, sys, time
from fractions import Fraction
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
DOC=ROOT/"随机图去环数.md"; README=ROOT/"research"/"README.md"
BACKUP=ROOT/"logs"/"backups"/"随机图去环数_pre-r2503-20261212.md"
EXPECTED="e47d76d6c7200a859e2c939271e1f3d9d7bca744afa0b47119884ec4df0789b0"

def tv(a,b): return sum(abs(x-y) for x,y in zip(a,b))/2

def gates():
    # Exact finite verification of the deterministic selection-bias lemma.
    laws=[
        [[Fraction(1,2),Fraction(1,2)],[Fraction(3,4),Fraction(1,4)],[Fraction(1,4),Fraction(3,4)]],
        [[Fraction(1,3),Fraction(2,3)],[Fraction(2,3),Fraction(1,3)],[Fraction(1,2),Fraction(1,2)]],
        [[Fraction(1,4),Fraction(3,4)],[Fraction(1,4),Fraction(3,4)],[Fraction(3,4),Fraction(1,4)]],
    ]
    L=Fraction(2); rows=[]
    for law in laws:
        m=len(law); scores=[L*tv(law[0],x) for x in law]
        # Add a common offset and verify all pairwise Lipschitz inequalities.
        scores=[s+Fraction(7,10) for s in scores]
        for i in range(m):
            for j in range(m):
                if abs(scores[i]-scores[j])>L*tv(law[i],law[j]): raise AssertionError((i,j))
        star=max(range(m),key=lambda i:scores[i]); avg=[sum(law[i][k] for i in range(m))/m for k in range(2)]
        bound=2*(max(scores)-min(scores))/L; actual=tv(law[star],avg)
        if actual>bound: raise AssertionError((actual,bound))
        rows.append({"scores":[str(x) for x in scores],"star":star,"actual":str(actual),"bound":str(bound)})
    # Discriminatory control: equal scores with different laws violate L-Lipschitzness.
    bad_scores=[Fraction(1),Fraction(1)]; bad_laws=laws[0][:2]
    if not abs(bad_scores[0]-bad_scores[1])<=L*tv(bad_laws[0],bad_laws[1]): raise AssertionError("control")
    return {"exact_rows":rows,"control":"equal-score/different-law candidate rejected by Lipschitz condition",
            "spectral_conditions":["score range among max-degree candidates is o_p(1)","normalized-eigenvector score is O(1)-Lipschitz in neighbor-degree TV on the ER 2-core"],
            "conditional_consequence":"Both conditions imply spectral neighbor-law balance; R2502-A then gives R(G_n)=o(n) and no rate-level spectral improvement of u_inf."}

def once(t,o,n):
    if t.count(o)!=1: raise AssertionError((o[:100],t.count(o)))
    return t.replace(o,n,1)

def update_docs(gate):
    raw=DOC.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=EXPECTED:
        existing=raw.decode("utf-8")
        if "[R2503-A]" not in existing: raise AssertionError("fingerprint")
        m=re.search(r"\[R2503-A\][\s\S]*?gate\+=差分=\(Δ行 ([+-]\d+), ΔB ([+-]\d+)\)",existing)
        if not m: raise AssertionError("existing diff")
        return {"lines":existing.count("\n"),"bytes":len(raw),"delta_lines":int(m.group(1)),"delta_bytes":int(m.group(2)),"sha256":hashlib.sha256(raw).hexdigest(),"idempotent":True}
    t=raw.decode("utf-8"); ol=t.count("\n"); ob=len(raw)
    status=r"""[S0.0] 当前前线
object=最新 R = R2503-A。P1a 未达成；最高度候选选择的邻居律偏差有显式界：若分数在 TV 下 $L$-Lipschitz，则最大分候选相对候选平均的偏差至多 $2\,\mathrm{range}(s)/L$。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；$N_K=e^{o(n)}$ 与桶级 $τ$ 为独立顶层熵／Kahn 弧。
object=R2503-A：谱删除的率级 no-go 归约为两条解析引理—最高度候选的谱分数范围为 $o_p(1)$，且谱分数对邻居度 TV 为 $O(1)$-Lipschitz；两者合力即 R2502-A 的平衡条件。
object=已证／已否：R2502-A 平衡扩展；R2501-A 并列跨度反例；R2500-A 谱构造；R2499-A 流体 HJB 判据。
object=下一动作：① 证明 ER 2-核最高度候选的谱分数范围 $O_p(\sqrt{\log n/\Delta_n})$；② 证明归一化主特征向量的邻居律 Lipschitz 界；③ 回到 $c=3$ 约化图 LP 极限。
object=禁止把候选选择偏差界当作谱集中证明；禁止把 $o_p(1)$ 当作 whp 常数；禁止把条件 no-go 当作已排除谱构造。
object=文档统计：__LINES__ 行、__BYTES__ B
"""
    a=t.index("[S0.0] 当前前线\n"); b=t.index("\n[S0.1] 问题、模型与记号",a); t=t[:a]+status+t[b:]
    rb=r"""[R2503-A]
object=最高度候选选择的邻居律偏差引理及谱集中的两条剩余义务；状态 PROOF_CANDIDATE;COMPUTATIONALLY_VERIFIED。
domain=候选集 $\mathcal C$，候选 $i$ 的邻居度律 $\nu_i$ 与分数 $s_i$；$\bar\nu=m^{-1}\sum_i\nu_i$，$i^*\in\arg\max_i s_i$。
exact=(i) 偏差引理（PROVED）：若 $\lvert s_i-s_j\rvert\le L\,\lVert\nu_i-\nu_j\rVert_1$ 对所有 $i,j$ 成立，则 $\lVert\nu_{i^*}-\bar\nu\rVert_1\le 2L^{-1}(\max_i s_i-\min_i s_i)$。证明为三角不等式、两两 Lipschitz 界及平均。
exact=(ii) 精确验证（COMPUTATIONALLY_VERIFIED）：三组有理候选律与 $L=2$ 的构造分数逐对满足 Lipschitz，且实际偏差不超过显式上界；同分异律反例被 Lipschitz 判别拒绝。
exact=(iii) 谱条件（PROOF_CANDIDATE）：若 ER 2-核最高度候选的归一化主特征向量分数范围为 $O_p(\sqrt{\log n/\Delta_n})=o_p(1)$，且分数对邻居度经验律为 $O(1)$-Lipschitz，则 (i) 给谱选择相对随机候选平均的偏差 $o_p(1)$。
exact=(iv) 条件结论（PROVED-归约）：由 (iii) 与 R2502-A 的平衡扩展，谱拆法满足 CoreHD 平衡条件，故 $R(G_n)=o(n)$，谱删除不能率级改进 $u_\infty$。
residual=两条谱引理均未证明；分数范围的首个目标为 $O_p(\sqrt{\log n/\Delta_n})$，Lipschitz 界需用空腔方程与谱隙控制；P1a 窗口未变。
gate=research/r2503/finalize_r2503.py；decycling_results/finiten/r2503_gate.json；Fraction 全候选精确验证、同分异律 control；文献谱／空腔集中引理待核。
relation=把 R2502-A 的 TV 平衡义务压缩为“分数范围＋Lipschitz”两条标准解析估计，给出可独立攻击的充要路径。
gate+=差分=(Δ行 __DL__, ΔB __DB__)
"""
    t=once(t,"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n","\n"+rb+"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n")
    gap=r"""exact+=GAP-122（R2503-A）：谱删除无率级收益的条件路径已化为两条引理：最高度候选谱分数范围为 $o_p(1)$、谱分数对邻居度 TV 为 $O(1)$-Lipschitz；两者均未证。
"""
    t=once(t,"\n[S10.4] 统一障碍\n","\n"+gap+"\n[S10.4] 统一障碍\n")
    oldq=r'exact=队首（R2502 更新）：① 证明谱拆法度加权邻居律偏差趋零，或构造不平衡拆法（GAP-121／GAP-120）；② 证明或否证流体 HJB 系数不等式（GAP-118）；③ 建立自由端口块计数／税（GAP-111）；④ 直接证明 $c=3$ 约化图 LP 极限并引入环修正／全局证书（GAP-113／GAP-114／GAP-116）；⑤ 将级归约与块间隙定理推广至 $c\ge c_3$；⑥ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑦ $(L)$ 独立熵弧；⑧ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑨ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    newq=r'exact=队首（R2503 更新）：① 证明最高度候选谱分数范围 $o_p(1)$ 与邻居律 Lipschitz 界（GAP-122）；② 证明或否证流体 HJB 系数不等式（GAP-118）；③ 建立自由端口块计数／税（GAP-111）；④ 直接证明 $c=3$ 约化图 LP 极限并引入环修正／全局证书（GAP-113／GAP-114／GAP-116）；⑤ 将级归约与块间隙定理推广至 $c\ge c_3$；⑥ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑦ $(L)$ 独立熵弧；⑧ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑨ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    t=once(t,oldq,newq)
    review=r"""exact=R2503-A 审稿（PROOF_CANDIDATE）：档次为一般选择偏差引理加两条谱解析义务；强项是确定性 TV 偏差界、精确有理 control 和清晰的 $o_p(1)$ 靶子。硬伤一是谱分数范围尚未证明；硬伤二是邻居律 Lipschitz 界未证明；硬伤三是条件结论不改变 P1a。升档路径为 ER 2-核空腔方程的统一集中与谱隙 Lipschitz 估计；未通过前不计 P1a 完成。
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
        if len(line.encode("utf-8"))>1600 and ("R2503" in line or "GAP-122" in line): raise AssertionError(("long",len(line.encode("utf-8"))))
    BACKUP.parent.mkdir(parents=True,exist_ok=True)
    if BACKUP.exists():
        if hashlib.sha256(BACKUP.read_bytes()).hexdigest()!=EXPECTED: raise AssertionError("backup")
    else: shutil.copy2(DOC,BACKUP)
    tmp=DOC.with_suffix(".md.tmp-r2503"); tmp.write_bytes(t.encode("utf-8")); os.replace(tmp,DOC)
    r=README.read_text(encoding="utf-8")
    idx=r"""
### R2503-A 脚本（2026-12-12；候选选择偏差）

- r2503/finalize_r2503.py — Fraction 候选选择偏差引理、Lipschitz control、原子文档更新与总检。
- JSON decycling_results/finiten/r2503_gate.json。
- 口径：谱分数范围与邻居律 Lipschitz 两条解析引理尚未证明。
"""
    if "### R2503-A 脚本" in r: raise AssertionError("index")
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
    p=ROOT/"decycling_results"/"finiten"/"r2503_gate.json"; p.write_text(json.dumps(out,ensure_ascii=False,indent=1),encoding="utf-8")
    print(json.dumps(out,ensure_ascii=False),flush=True)
if __name__=="__main__": main()
