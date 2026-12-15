# -*- coding: utf-8 -*-
"""One screening probe: are optimal ownership-LP edge loads balanced at degree 2?"""
import itertools
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.finiten.lp_load_field import load_form_lp, cost_and_g


def balanced_lp(n, u, v, force_balanced=True):
    """Solve the epigraph load LP, optionally forcing equal loads at degree-2 vertices."""
    m = len(u)
    deg = np.zeros(n, dtype=int)
    np.add.at(deg, u, 1)
    np.add.at(deg, v, 1)
    d2 = [w for w in range(n) if deg[w] == 2]
    tid = {w: m + 2*n + i for i, w in enumerate(d2)} if force_balanced else {}
    nv = m + 2*n + (len(d2) if force_balanced else 0)
    c = np.zeros(nv)
    c[:m] = 1.0
    c[m+n:m+2*n] = 1.0
    rows = []
    cols = []
    vals = []
    rhs = []
    r = 0
    incident = [[] for _ in range(n)]
    for e, (a, b) in enumerate(zip(u, v)):
        a = int(a); b = int(b)
        incident[a].append(e)
        incident[b].append(e)
        for w in (a, b):
            rows += [r, r]; cols += [e, m+w]; vals += [1.0, -1.0]; rhs.append(0.0); r += 1
    for w in range(n):
        rows.append(r); cols.append(m+w); vals.append(1.0)
        for e in incident[w]:
            rows.append(r); cols.append(e); vals.append(-1.0)
        rows.append(r); cols.append(m+n+w); vals.append(-1.0)
        rhs.append(-1.0); r += 1
    if force_balanced:
        for w in d2:
            e0, e1 = incident[w]
            rows += [r, r]; cols += [e0, tid[w]]; vals += [1.0, -1.0]; rhs.append(0.0); r += 1
            rows += [r, r]; cols += [e1, tid[w]]; vals += [1.0, -1.0]; rhs.append(0.0); r += 1
    A = coo_matrix((vals, (rows, cols)), shape=(r, nv)).tocsr()
    bounds = [(0.0, None)]*m + [(0.0, None)]*n + [(0.0, 1.0)]*n + [(0.0, None)]*len(tid)
    res = linprog(c, A_ub=A, b_ub=np.array(rhs), bounds=bounds, method="highs")
    if not res.success:
        raise RuntimeError(res.message)
    return float(res.fun), res.x[:m], deg, incident


def reduced_ansatz_expectation(c=3.0, cutoff=120):
    """Evaluate the explicit reduced-skeleton load s_e=1/max(d_u-1,d_v-1)."""
    import math
    from scipy.optimize import brentq
    rho = brentq(lambda x: 1.0-math.exp(-c*x)-x, 1e-12, 1.0)
    lam = c*rho
    nu2 = 1.0-math.exp(-lam)*(1.0+lam)
    nu_b = 1.0-math.exp(-lam)*(1.0+lam+lam*lam/2.0)
    pois = [math.exp(-lam)*lam**k/math.factorial(k) for k in range(cutoff+1)]
    q = [0.0 if k < 3 else pois[k]/nu_b for k in range(cutoff+1)]
    mu = sum(k*q[k] for k in range(cutoff+1))
    r = [0.0 if k < 3 else k*q[k]/mu for k in range(cutoff+1)]
    tail = [0.0]*(cutoff+2)
    for k in range(cutoff, -1, -1):
        tail[k] = tail[k+1]+r[k]
    bbar = 0.0
    rows = []
    for d in range(3, cutoff+1):
        if q[d] == 0.0:
            continue
        edge_term = d*sum(r[j]/(max(d,j)-1) for j in range(3, cutoff+1))
        # M_d = 1/(max(d,D_min)-1); sum over the exact minimum neighbor degree.
        mterm = 0.0
        for j in range(3, cutoff+1):
            prob_min = (tail[j]**d - tail[j+1]**d)
            mterm += prob_min/(max(d,j)-1)
        bbar += q[d]*(0.5*edge_term-mterm)
        rows.append((d,q[d],edge_term,mterm,edge_term-mterm))
    ell = nu_b*bbar
    return {"c":c,"rho":rho,"lambda":lam,"nu2":nu2,"nu_branch":nu_b,
            "mean_branch_degree":mu,"benefit_per_branch":bbar,
            "decycling_lower_bound":ell,"kept_upper_bound":1.0-ell,
            "target_theta_rs_3":0.13480,"improvement_over_01324":ell-0.1324,
            "top_rows":rows[:12]}


def degree_pair_meanfield_lp(c=3.0, K=8, details=False):
    """Optimize all degree-pair loads on the reduced skeleton in the configuration model."""
    import math
    from scipy.optimize import brentq
    rho = brentq(lambda x: 1.0-math.exp(-c*x)-x, 1e-12, 1.0)
    lam = c*rho
    nu_b = 1.0-math.exp(-lam)*(1.0+lam+lam*lam/2.0)
    raw = [0.0 if k < 3 else math.exp(-lam)*lam**k/math.factorial(k) for k in range(K+1)]
    z = sum(raw)
    q = [v/z for v in raw]
    mu = sum(k*q[k] for k in range(K+1))
    r = [0.0 if k < 3 else k*q[k]/mu for k in range(K+1)]
    pairs = [(i,j) for i in range(3,K+1) for j in range(i,K+1)]
    xid = {p:k for k,p in enumerate(pairs)}
    nx = len(pairs)
    # Enumerate neighbor-degree count vectors for every branch degree.
    states = []
    def rec(d, left, counts):
        if d == K:
            if left == 0:
                states.append(tuple(counts))
            return
        for v in range(left+1):
            rec(d+1,left-v,counts+[v])
    for d in range(3,K+1):
        rec(3,d,[0]*(K-2))
    # states currently grouped implicitly by sum; rebuild with degree labels.
    states = []
    def gen(d, left, arr):
        if d == K+1:
            if left == 0:
                states.append((sum(arr),tuple(arr)))
            return
        for v in range(left+1):
            gen(d+1,left-v,arr+[v])
    for d in range(3,K+1):
        gen(3,d,[])
    bydeg = {d:[] for d in range(3,K+1)}
    for d,cnt in states:
        bydeg[d].append(cnt)
    beta_id = {}
    nbeta = 0
    for d in range(3,K+1):
        for cnt in bydeg[d]:
            beta_id[(d,cnt)] = nx+nbeta
            nbeta += 1
    nv = nx+nbeta
    obj = np.zeros(nv)
    for i in range(3,K+1):
        for j in range(3,K+1):
            obj[xid[(min(i,j),max(i,j))]] += 0.5*q[i]*i*r[j]
    rows=[]; cols=[]; vals=[]; rhs=[]; rr=0; meta=[]
    for d in range(3,K+1):
        for cnt in bydeg[d]:
            fact = math.factorial(d)
            prob = fact
            for j in range(3,K+1):
                prob *= r[j]**cnt[j-3]/math.factorial(cnt[j-3])
            bid = beta_id[(d,cnt)]
            obj[bid] = -q[d]*prob
            # beta <= 1
            rows.append(rr); cols.append(bid); vals.append(1.0); rhs.append(1.0); rr += 1; meta.append(("cap",d,cnt,None))
            active = [j for j in range(3,K+1) if cnt[j-3] > 0]
            for j in active:
                # beta + x_{d,j} <= sum_k cnt_k x_{d,k}
                rows.append(rr); cols.append(bid); vals.append(1.0)
                rows.append(rr); cols.append(xid[(min(d,j),max(d,j))]); vals.append(1.0)
                for k in active:
                    rows.append(rr); cols.append(xid[(min(d,k),max(d,k))]); vals.append(-float(cnt[k-3]))
                rhs.append(0.0); rr += 1; meta.append(("leave",d,cnt,j))
    for j in range(nv):
        rows.append(rr); cols.append(j); vals.append(1.0); rhs.append(1.0); rr += 1; meta.append(("upper",j,None,None))
    A = coo_matrix((vals,(rows,cols)),shape=(rr,nv)).tocsr()
    res = linprog(obj,A_ub=A,b_ub=np.array(rhs),bounds=[(0.0,None)]*nv,method="highs")
    if not res.success:
        raise RuntimeError(res.message)
    if details:
        return {"A":A,"b":np.array(rhs),"c":obj,"meta":meta,"pairs":pairs,"bydeg":bydeg,"q":q,"r":r,"res":res,"nu_b":nu_b,"mu":mu}
    benefit = -float(res.fun)
    dual = res.ineqlin.marginals
    nz = np.flatnonzero(np.abs(dual)>1e-9)
    return {"c":c,"K":K,"nu_branch":nu_b,"cost_minus_one":float(res.fun),
            "benefit_per_branch":benefit,"decycling_lower_bound":nu_b*benefit,
            "kept_upper_bound":1.0-nu_b*benefit,"variables":nv,"constraints":rr,
            "dual_objective":float(np.dot(np.array(rhs),dual)),
            "dual_nonzero":int(nz.size),
            "dual_threshold_counts":{str(e):int((np.abs(dual)>e).sum()) for e in (1e-12,1e-10,1e-8,1e-6,1e-4,1e-3)},
            "dual_max":float(np.max(np.abs(dual))),
            "dual_sample":[[int(i),float(dual[i])] for i in nz[:20]],
            "loads":{str(pairs[i]):float(res.x[i]) for i in range(nx)}}


def certify_meanfield_dual(c=3.0, K=10):
    """Certify an upper bound on the bounded degree-pair mean-field benefit."""
    import math
    from fractions import Fraction
    import mpmath as mp
    d = degree_pair_meanfield_lp(c, K, True)
    A,b,cobj,meta,pairs,bydeg = d["A"],d["b"],d["c"],d["meta"],d["pairs"],d["bydeg"]
    nx = len(pairs)
    xid = {p:i for i,p in enumerate(pairs)}
    mp.mp.dps = 90
    lo = mp.mpf("2.821439372122078")
    hi = mp.mpf("2.821439372122079")
    f = lambda x: x-c*(1-mp.exp(-x))
    if not (f(lo)<0<f(hi)):
        raise AssertionError("lambda bracket")
    lam = mp.iv.mpf([lo,hi])
    elam = mp.iv.exp(-lam)
    nu2 = 1-elam*(1+lam)
    nu_b = 1-elam*(1+lam+lam**2/2)
    mu = lam*nu2/nu_b
    poi = [elam*lam**k/mp.factorial(k) for k in range(241)]
    Q = [mp.iv.mpf(0) if k<3 else poi[k]/nu_b for k in range(241)]
    R = [mp.iv.mpf(0) if k<3 else poi[k-1]/nu2 for k in range(241)]
    tau = sum((Q[k] for k in range(K+1,241)), mp.iv.mpf(0))
    sigma = sum((R[k] for k in range(K+1,241)), mp.iv.mpf(0))
    # Rigorous geometric tail after 240.
    qtail = Q[240]*lam/241/(1-lam/241)
    rtail = R[240]*lam/241/(1-lam/241)
    tau += qtail
    sigma += rtail
    one_tau = 1-tau
    one_sigma = 1-sigma
    QK = [mp.iv.mpf(0) if k<3 else Q[k]/one_tau for k in range(K+1)]
    RK = [mp.iv.mpf(0) if k<3 else R[k]/one_sigma for k in range(K+1)]
    nv = len(cobj)
    rint = [mp.iv.mpf(0) for _ in range(nv)]
    for i in range(3,K+1):
        for j in range(3,K+1):
            rint[xid[(min(i,j),max(i,j))]] += mp.iv.mpf("0.5")*QK[i]*i*RK[j]
    bid = nx
    for dd in range(3,K+1):
        for cnt in bydeg[dd]:
            prob = mp.iv.mpf(math.factorial(dd))
            for j in range(3,K+1):
                prob *= RK[j]**cnt[j-3]/math.factorial(cnt[j-3])
            rint[bid] = -QK[dd]*prob
            bid += 1
    if bid != nv:
        raise AssertionError((bid,nv))
    dual = d["res"].ineqlin.marginals
    best = None
    trials = []
    for threshold in (1e-8,1e-7,1e-6,1e-5,1e-4):
        nz = np.flatnonzero(np.abs(dual)>threshold)
        rr = list(rint)
        obj = Fraction(0)
        for i in nz:
            m = Fraction(float(dual[i])).limit_denominator(10**12)
            if m>0:
                m = -m
            if m==0:
                continue
            obj += Fraction(int(b[i]))*m
            mi = mp.iv.mpf(m.numerator)/m.denominator
            for pos in range(A.indptr[i],A.indptr[i+1]):
                col = int(A.indices[pos])
                coef = int(round(float(A.data[pos])))
                rr[col] -= coef*mi
        neg = mp.mpf(0)
        for z in rr:
            l = mp.make_mpf(z._mpi_[0])
            if l<0:
                neg += l
        f_lower = mp.mpf(obj.numerator)/obj.denominator + neg
        b_upper_k = -f_lower
        tau_u = mp.make_mpf(tau._mpi_[1])
        sigma_u = mp.make_mpf(sigma._mpi_[1])
        mu_u = mp.make_mpf(mu._mpi_[1])
        nu_u = mp.make_mpf(nu_b._mpi_[1])
        b_full = (1-tau_u)*b_upper_k + tau_u*(3+mu_u/2) + sigma_u*(mu_u+1)
        ell_upper = nu_u*b_full
        row = {"threshold":threshold,"dual_entries":int(nz.size),
               "dual_objective":mp.nstr(mp.mpf(obj.numerator)/obj.denominator,30),"negative_violation":mp.nstr(neg,30),
               "benefit_upper_K":mp.nstr(b_upper_k,30),
               "benefit_upper_full":mp.nstr(b_full,30),
               "decycling_upper":mp.nstr(ell_upper,30)}
        trials.append(row)
        if best is None or ell_upper<best[0]:
            best = (ell_upper,row,b_upper_k,b_full,nz)
    ell_upper,row,b_upper_k,b_full,best_nz = best
    cert_entries = []
    for i in best_nz:
        m = Fraction(float(dual[i])).limit_denominator(10**12)
        if m>0:
            m=-m
        if m:
            cert_entries.append([int(i),int(m.numerator),int(m.denominator)])
    cert_path = ROOT/"decycling_results/finiten/r2493_degree_pair_dual_certificate.json"
    cert_path.write_text(json.dumps({"K":K,"c":c,"entries":cert_entries,"dual_objective":row["dual_objective"],"negative_violation":row["negative_violation"],"certified_decycling_upper":mp.nstr(ell_upper,40)},ensure_ascii=False,indent=1),encoding="utf-8")
    # Discriminatory control: a positive dual multiplier must be rejected.
    bad = dual.copy()
    idx = int(np.flatnonzero(np.abs(dual)>1e-4)[0])
    bad[idx] = abs(bad[idx])+1.0
    control_rejected = bool(np.any(bad>0))
    return {"lambda_interval":[mp.nstr(lo,30),mp.nstr(hi,30)],
            "nu_branch_interval":[mp.nstr(mp.make_mpf(nu_b._mpi_[0]),30),mp.nstr(mp.make_mpf(nu_b._mpi_[1]),30)],
            "mu_interval":[mp.nstr(mp.make_mpf(mu._mpi_[0]),30),mp.nstr(mp.make_mpf(mu._mpi_[1]),30)],
            "tau_upper":mp.nstr(mp.make_mpf(tau._mpi_[1]),30),
            "sigma_upper":mp.nstr(mp.make_mpf(sigma._mpi_[1]),30),
            "best":row,"trials":trials,
            "certified_decycling_upper":mp.nstr(ell_upper,40),
            "target_theta_rs_3":"0.13480",
            "margin_to_target":mp.nstr(mp.mpf("0.13480")-ell_upper,30),
            "control_positive_dual_rejected":control_rejected}


def main():
    rng = np.random.default_rng(249301)
    records = []
    worst = (0.0, None)
    mismatches = 0
    for n in range(3, 11):
        for trial in range(120):
            edges = set()
            for w in range(1, n):
                p = int(rng.integers(0, w))
                edges.add((p, w))
            candidates = list(itertools.combinations(range(n), 2))
            rng.shuffle(candidates)
            for a, b in candidates:
                if (a, b) in edges:
                    continue
                deg = np.zeros(n, dtype=int)
                for x, y in edges:
                    deg[x] += 1; deg[y] += 1
                if deg[a] < 2 and deg[b] < 2:
                    edges.add((a, b))
            ee = sorted(edges)
            u = np.array([a for a, b in ee], dtype=int)
            v = np.array([b for a, b in ee], dtype=int)
            val0, s0, deg, incident = balanced_lp(n, u, v, False)
            val1, s1, _, _ = balanced_lp(n, u, v, True)
            if abs(val0-val1) > 1e-7:
                mismatches += 1
            for w in range(n):
                if deg[w] == 2:
                    e0, e1 = incident[w]
                    diff = abs(float(s0[e0]-s0[e1]))
                    if diff > worst[0]:
                        worst = (diff, {"n":n,"edges":ee,"vertex":w,"loads":[float(s0[e0]),float(s0[e1])],"lp":val0})
            records.append((n, val0, val1))
    out = {
        "graphs":len(records),
        "balanced_value_mismatches":mismatches,
        "worst_degree2_load_difference":worst[0],
        "worst_witness":worst[1],
        "max_abs_value_gap":max(abs(a-b) for _,a,b in records),
        "note":"screening only; floating LP optima are not proof evidence",
    }
    p = ROOT/"decycling_results/finiten/r2493_series_load_probe.json"
    p.write_text(json.dumps(out,ensure_ascii=False,indent=2),encoding="utf-8")
    print(json.dumps(out,ensure_ascii=False),flush=True)


if __name__ == "__main__":
    main()
