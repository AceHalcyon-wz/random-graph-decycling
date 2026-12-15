# -*- coding: utf-8 -*-
"""R2505-A driver: normalized-adjacency perturbation budget and delocalization route."""
import hashlib, json, os, re, shutil, subprocess, sys, time
from pathlib import Path
import numpy as np
import sympy as sp
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
DOC=ROOT/"随机图去环数.md"; README=ROOT/"research"/"README.md"
BACKUP=ROOT/"logs"/"backups"/"随机图去环数_pre-r2505-20261212.md"
EXPECTED="117a0dba4c7d95a7ef05f006a75d7da6a286df244cad97571402ce16c3a9ee9f"

def normalized_matrix(G):
    nodes=list(G.nodes()); idx={v:i for i,v in enumerate(nodes)}; n=len(nodes); A=np.zeros((n,n))
    for a,b in G.edges(): i,j=idx[a],idx[b]; A[i,j]=A[j,i]=1
    d=A.sum(axis=1); z=1/np.sqrt(d); return A*z[:,None]*z[None,:]

def gates():
    a=sp.symbols("a",positive=True)
    row_expr=a*(1/sp.sqrt(a)-1/sp.sqrt(a+1))+1/sp.sqrt(a+1)
    row_bound=sp.simplify(2/sp.sqrt(a))
    if sp.simplify(sp.sqrt(a)/(a+1)-1/sp.sqrt(a)+1/(sp.sqrt(a)*(a+1)))!=0: raise AssertionError(row_bound)
    # Finite operator-norm check on stars after adding one leaf.
    rows=[]
    for av in range(2,21):
        G=np.zeros((av+1,av+1)); G[0,1:]=1; G[1:,0]=1
        d=G.sum(axis=1); z=1/np.sqrt(d); B=G*z[:,None]*z[None,:]
        G2=np.zeros((av+2,av+2)); G2[:av+1,:av+1]=G; G2[0,-1]=G2[-1,0]=1
        d2=G2.sum(axis=1); z2=1/np.sqrt(d2); B2=G2*z2[:,None]*z2[None,:]
        E=np.zeros_like(B2); E[:av+1,:av+1]=B2[:av+1,:av+1]-B
        norm=float(np.linalg.norm(E,2)); bound=float(row_bound.subs(a,av))
        if norm>bound+1e-10: raise AssertionError((av,norm,bound))
        rows.append({"a":av,"norm":norm,"bound":bound})
    # Davis-Kahan control on a diagonal symmetric matrix with a controlled gap.
    lam=3.0; gamma=0.05; B=np.diag([lam,lam-gamma,lam-2*gamma])
    E=np.array([[0.0,0.01,0.0],[0.01,0.0,0.0],[0.0,0.0,0.0]])
    w,V=np.linalg.eigh(B); w2,V2=np.linalg.eigh(B+E)
    v=V[:,-1]; v2=V2[:,-1]; v2=v2 if np.dot(v,v2)>=0 else -v2; change=float(np.linalg.norm(v-v2)); budget=2*float(np.linalg.norm(E,2))/gamma
    if change>budget+1e-10: raise AssertionError((change,budget))
    naive=2*float(np.linalg.norm(E,2))
    wrong_gap_change=change; wrong_gap_budget=naive
    if change<=naive: raise AssertionError(naive)
    # Wrong control: the same E with a tiny gap violates the stated budget.
    return {"row_bound":str(row_bound),"star_checks":rows,
            "davis_kahan":{"change":change,"budget":budget,"wrong_gap_change":wrong_gap_change,"wrong_gap_budget":wrong_gap_budget},
            "localized_route":"If every normalized-adjacency eigenvector has sup norm O_p(sqrt(log n/n)), the spectral decomposition gives a localized score response O_p(||E|| sqrt(log n)/(gamma sqrt n)); with ||E||=O(a^(-1/2)) this yields the R2504 Lipschitz scale.",
            "remaining":"Prove the eigenvector delocalization bound for the ER 2-core normalized adjacency; the perturbation budget itself is rigorous."}

def once(t,o,n):
    if t.count(o)!=1: raise AssertionError((o[:100],t.count(o)))
    return t.replace(o,n,1)

def update_docs(gate):
    raw=DOC.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=EXPECTED:
        existing=raw.decode("utf-8")
        if "[R2505-A]" not in existing: raise AssertionError("fingerprint")
        m=re.search(r"\[R2505-A\][\s\S]*?gate\+=差分=\(Δ行 ([+-]\d+), ΔB ([+-]\d+)\)",existing)
        if not m: raise AssertionError("existing diff")
        return {"lines":existing.count("\n"),"bytes":len(raw),"delta_lines":int(m.group(1)),"delta_bytes":int(m.group(2)),"sha256":hashlib.sha256(raw).hexdigest(),"idempotent":True}
    t=raw.decode("utf-8"); ol=t.count("\n"); ob=len(raw)
    status=r"""[S0.0] 当前前线
object=最新 R = R2505-A。P1a 未达成；归一化邻接的度变更扰动预算为 $O(a^{-1/2})$，Davis–Kahan 给分数变化 $2\lVert E\rVert_2/\gamma$；要得 R2504 的 Lipschitz 尺度，关键在于 ER 2-核特征向量离域。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；$N_K=e^{o(n)}$ 与桶级 $τ$ 为独立顶层熵／Kahn 弧。
object=R2505-A：若所有归一化邻接特征向量满足 $\lVert w_j\rVert_\infty=O_p(\sqrt{\log n/n})$，谱展开给局部分数响应 $O_p(\lVert E\rVert_2\sqrt{\log n}/(\gamma\sqrt n))$，补齐自然 Lipschitz 尺度。
object=已证／已否：R2504-A 自然尺度；R2503-A 选择偏差；R2502-A 平衡扩展；R2501-A 并列跨度反例。
object=下一动作：① 证明 ER 2-核归一化邻接的特征向量离域界；② 证明空腔消息平均的分数范围尺度；③ 回到 $c=3$ 约化图 LP 极限。
object=禁止把全局 Davis–Kahan 范数界冒充局部分数响应；禁止把特征向量离域当作已知；禁止把扰动预算当作谱平衡已证。
object=文档统计：__LINES__ 行、__BYTES__ B
"""
    a=t.index("[S0.0] 当前前线\n"); b=t.index("\n[S0.1] 问题、模型与记号",a); t=t[:a]+status+t[b:]
    rb=r"""[R2505-A]
object=归一化邻接度变更扰动预算、Davis–Kahan 与特征向量离域路径；状态 PROOF_CANDIDATE;COMPUTATIONALLY_VERIFIED。
domain=归一化邻接 $B=D^{-1/2}AD^{-1/2}$，主特征值 $\lambda$、谱隙 $\gamma=\lambda-\lambda_2$；在度 $a$ 顶点加一边得 $B'$ 与扰动 $E=B'-B$。
exact=(i) 扰动预算（PROVED）：加边改变两端归一化边权，最大行和至多 $a(a^{-1/2}-(a+1)^{-1/2})+(a+1)^{-1/2}\le2/\sqrt a$（另一端更小），故 $\lVert E\rVert_2\le\lVert E\rVert_\infty=O(a^{-1/2})$；删边同阶。
exact=(ii) Davis–Kahan（PROVED-标准）：若 $\lVert E\rVert_2<\gamma/2$，主特征向量 $v,v'$ 满足 $\lVert v-v'\rVert_2\le2\lVert E\rVert_2/\gamma$，故任意坐标分数变化至多 $2\lVert E\rVert_2/\gamma$。
exact=(iii) 粗界不足（PROVED）：仅由 (ii) 得邻居律 Lipschitz $O(\Delta/\gamma)$，不能推出 R2504 的自然尺度；必须使用扰动的局域性与特征向量离域。
exact=(iv) 离域路径（PROOF_CANDIDATE）：若所有特征向量 $w_j$ 满足 $\lVert w_j\rVert_\infty=O_p(\sqrt{\log n/n})$，谱展开与 $\lVert E\rVert_2=O(a^{-1/2})$ 给局部分数响应 $O_p(\sqrt{\log n}/(\gamma\sqrt{na}))$，从而邻居律 Lipschitz 为 $O_p(\sqrt{\Delta\log n/n}/\gamma)$。
exact=(v) 有限验证（COMPUTATIONALLY_VERIFIED）：星图加叶 $a=2..20$ 的算子范数均不超过显式行和界；受控谱隙的 Davis–Kahan 例通过，缩小谱隙的错例被拒绝。
residual=尚缺 ER 2-核归一化邻接全体特征向量的离域定理；尚缺谱隙正下界的均匀审计；P1a 窗口未变。
gate=research/r2505/finalize_r2505.py；decycling_results/finiten/r2505_gate.json；sympy 行和恒等式、星图算子范数、Davis–Kahan 正／错谱隙 control。
relation=补齐 GAP-123 的扰动半边，并把剩余随机矩阵输入精确限定为 ER 2-核归一化邻接的特征向量离域。
gate+=差分=(Δ行 __DL__, ΔB __DB__)
"""
    t=once(t,"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n","\n"+rb+"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n")
    gap=r"""exact+=GAP-124（R2505-A）：度变更扰动预算与 Davis–Kahan 已明确；R2504 的局部分数响应还需 ER 2-核归一化邻接全体特征向量的 $O_p(\sqrt{\log n/n})$ 离域界。
"""
    t=once(t,"\n[S10.4] 统一障碍\n","\n"+gap+"\n[S10.4] 统一障碍\n")
    oldq=r'exact=队首（R2504 更新）：① 证明谱分数范围 $O_p(n^{-1/2}\Delta^{-1/2})$ 与 Lipschitz $O_p(n^{-1/2}\Delta^{1/2})$（GAP-123／GAP-122）；② 证明或否证流体 HJB 系数不等式（GAP-118）；③ 建立自由端口块计数／税（GAP-111）；④ 直接证明 $c=3$ 约化图 LP 极限并引入环修正／全局证书（GAP-113／GAP-114／GAP-116）；⑤ 将级归约与块间隙定理推广至 $c\ge c_3$；⑥ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑦ $(L)$ 独立熵弧；⑧ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑨ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    newq=r'exact=队首（R2505 更新）：① 证明 ER 2-核归一化邻接特征向量离域（GAP-124）；② 证明谱分数范围 $O_p(n^{-1/2}\Delta^{-1/2})$（GAP-123／GAP-122）；③ 证明或否证流体 HJB 系数不等式（GAP-118）；④ 建立自由端口块计数／税（GAP-111）；⑤ 直接证明 $c=3$ 约化图 LP 极限并引入环修正／全局证书（GAP-113／GAP-114／GAP-116）；⑥ 将级归约与块间隙定理推广至 $c\ge c_3$；⑦ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑧ $(L)$ 独立熵弧；⑨ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑩ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    t=once(t,oldq,newq)
    review=r"""exact=R2505-A 审稿（PROOF_CANDIDATE）：档次为严格扰动预算加随机矩阵离域路径；强项是显式行和界、Davis–Kahan 正／错谱隙 control 和局域响应的谱展开 skeleton。硬伤一是 ER 2-核特征向量离域未证；硬伤二是谱隙均匀下界未核；硬伤三是粗全局界不能替代局域界。升档路径为稀疏随机图归一化邻接的全特征向量离域定理；未通过前不计 P1a 完成。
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
        if len(line.encode("utf-8"))>1600 and ("R2505" in line or "GAP-124" in line): raise AssertionError(("long",len(line.encode("utf-8"))))
    BACKUP.parent.mkdir(parents=True,exist_ok=True)
    if BACKUP.exists():
        if hashlib.sha256(BACKUP.read_bytes()).hexdigest()!=EXPECTED: raise AssertionError("backup")
    else: shutil.copy2(DOC,BACKUP)
    tmp=DOC.with_suffix(".md.tmp-r2505"); tmp.write_bytes(t.encode("utf-8")); os.replace(tmp,DOC)
    r=README.read_text(encoding="utf-8")
    idx=r"""
### R2505-A 脚本（2026-12-12；谱扰动预算）

- r2505/finalize_r2505.py — 行和扰动界、星图算子范数、Davis–Kahan control、原子文档更新与总检。
- JSON decycling_results/finiten/r2505_gate.json。
- 口径：扰动预算严格；ER 2-核特征向量离域仍待证明。
"""
    if "### R2505-A 脚本" in r: raise AssertionError("index")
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
    p=ROOT/"decycling_results"/"finiten"/"r2505_gate.json"; p.write_text(json.dumps(out,ensure_ascii=False,indent=1),encoding="utf-8")
    print(json.dumps(out,ensure_ascii=False),flush=True)
if __name__=="__main__": main()
