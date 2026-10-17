import sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
# -*- coding: utf-8 -*-
"""E0 的"预算/覆盖"重表述: E0(G)=min{|S|: sum_{v in S}(deg(v)-1) - e(S) >= m-n}
验证 (小图暴力) + 凸 QP 松弛 (均值场) + 有限 n QP 求解.
"""
import numpy as np, random
from scipy.optimize import minimize
from decycling.graphthy.mathcore import analytic_core, pois

def budget_min_brute(adj, n):
    deg = [len(adj[v]) for v in range(n)]
    m = sum(deg)//2
    r = m - n
    best = n
    for mask in range(1<<n):
        s = bin(mask).count('1')
        if s>=best: continue
        S=[i for i in range(n) if mask>>i &1]
        g = sum(deg[v]-1 for v in S)
        eS = sum(1 for v in S for w in adj[v] if w in S and v<w)
        if g - eS >= r: best=s
    return best

def is_pf_complement(adj, n, mask):
    alive=[i for i in range(n) if not (mask>>i &1)]
    idx={v:k for k,v in enumerate(alive)}; mm=len(alive); seen=[False]*mm
    def comp(v):
        st=[v]; seen[v]=True; V=0; E=0
        while st:
            u=st.pop(); V+=1
            for w in adj[alive[u]]:
                if w in idx:
                    E+=1; ww=idx[w]
                    if not seen[ww]: seen[ww]=True; st.append(ww)
        return V, E//2
    for v in range(mm):
        if not seen[v]:
            V,E=comp(v)
            if E>V: return False
    return True

def brute_E0(adj, n):
    best=n
    for mask in range(1<<n):
        s=bin(mask).count('1')
        if s>=best: continue
        if is_pf_complement(adj,n,mask): best=s
    return best

def verify(ntrials=300):
    random.seed(1); ok=tot=0
    for _ in range(ntrials):
        n=random.randint(3,9)
        adj=[[] for _ in range(n)]
        for i in range(n):
            for j in range(i+1,n):
                if random.random()<0.4: adj[i].append(j); adj[j].append(i)
        if any(len(a)<2 for a in adj): continue
        tot+=1
        if brute_E0(adj,n)==budget_min_brute(adj,n): ok+=1
        else: print("MISMATCH n=",n)
    print(f"[budget reform verify] {ok}/{tot} match")

def meanfield_qp(c, K=120):
    """均值场凸 QP: min sum_d pi_d x_d s.t. sum pi_d(d-1)x_d - (sum pi_d d x_d)^2/(2 dbar) >= r/n2.
    返回 (最优值 per core vertex, x*)."""
    ac=analytic_core(c); lam=ac["lam"]; n2=ac["n2"]; r=ac["r"]
    pi=pois(lam,K); pi[0]=pi[1]=0.0
    d=np.arange(K+1,dtype=float)
    dbar=float((d*pi).sum())
    rc=r/n2  # 每核顶点超额
    # 变量 x[2..K]
    idx=np.arange(2,K+1)
    def obj(x):
        return float((pi[idx]*x).sum())
    def con(x):
        g=float((pi[idx]*(idx-1)*x).sum()) - float((pi[idx]*idx*x).sum())**2/(2*dbar)
        return g - rc  # >=0
    # 起始: 均匀 theta 估计
    x0=np.full(len(idx),0.5)
    cons={'type':'ineq','fun':con}
    bnd=[(0,1)]*len(idx)
    res=minimize(obj,x0,bounds=bnd,constraints=[cons],method='SLSQP',
                 options={'maxiter':2000,'ftol':1e-14})
    return float(res.fun), res.x, res.success, res

if __name__=="__main__":
    verify()
    print("\n=== 均值场凸 QP 松弛 (per core vertex) ===")
    import sys
    from decycling.graphthy.mathcore import psi_const, alpha_star, u_fluid_extrap
    for c in [3,4,6,8,10]:
        val,x,suc,res = meanfield_qp(c)
        ac=analytic_core(c); n2=ac["n2"]
        val_per_n = val*n2
        ps=psi_const(c); al=1-alpha_star(c)
        uf = u_fluid_extrap(c) if c<=8 else float('nan')
        print("c=%g: QP_val/n=%.5f  (per-core=%.5f)  | Psi=%.5f 1-alpha=%.5f u_fluid=%.5f" % (c, val_per_n, val, ps, al, uf))
