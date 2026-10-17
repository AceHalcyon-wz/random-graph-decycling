# -*- coding: utf-8 -*-
"""High-precision certified constants at c0 = 21/20 (and neighbors).
Pure mpmath; Poisson tails truncated with explicit remainder bounds."""

# --- 项目根路径引导 (本脚本位于 pipelines/, 需把项目根加入 sys.path) ---
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))

import mpmath as mp
mp.mp.dps = 70

def pois_pmf(lam, K):
    q = [mp.mpf(0)]*(K+1)
    q[0] = mp.e**(-lam)
    for j in range(1, K+1):
        q[j] = q[j-1]*lam/j
    return q

def pois_tail(K, lam):
    # P(Pois(lam) >= K+1), bound via lambda^(K+1)/(K+1)! * exp(lam) (geometric ratio <= lam/(K+2)*...)
    q = pois_pmf(lam, K)
    s = mp.mpf(0)
    # sum from K+1 to infinity using ratio recurrence bound: tail <= q[K]*lam/(K+1) / (1-lam/(K+2))
    return q[K]*lam/(K+1)/(1-lam/(K+2))

def bisect(f, lo, hi, it=400):
    flo, fhi = f(lo), f(hi)
    for _ in range(it):
        mid = (lo+hi)/2
        fm = f(mid)
        if flo*fm <= 0:
            hi, fhi = mid, fm
        else:
            lo, flo = mid, fm
    return (lo+hi)/2

def rho_of(c):
    return bisect(lambda r: 1-mp.e**(-c*r)-r, mp.mpf('1e-30'), mp.mpf(1))

def binom_thin_row(i, z):
    # distribution of Bin(i,z)
    row = [mp.mpf(0)]*(i+1)
    row[0] = (1-z)**i
    for k in range(1, i+1):
        row[k] = row[k-1]*(i-k+1)/k*z/(1-z) if z != 1 else (mp.mpf(1) if k==i else 0)
    return row

def peel_msg(raw, it=200, tol=mp.mpf('1e-55')):
    """Edge-message fixed point zeta (largest root of h(z)=0).

    h(z) = sum_k w_k (1-(1-z)^{k-1}) - z, w_k = k raw_k / sum_j j raw_j.
    h 在 [0,1] 上凹, h(0)=0, h(1)=-w_1<=0, h'(z) 单调递减, 故:
      h'(0) = nu-1 <= 0 (次临界) -> 最大根为 0;
      否则先二分 h' 定位峰值, 再二分 h 定位唯一根.

    注意: 原先的 Picard 迭代 (z <- phi(z), 从 z=1 出发) 在临界附近以
    O(1/t) 速度收敛, 20000 步后仍残留虚假的正 zeta, 使核质量被高估、
    末轮 theta 偏大 (c=1.05 处 u* 高估约 4%). 二分对单调/凹函数无此问题.
    """
    K = len(raw)-1
    dbar = sum(k*raw[k] for k in range(K+1))
    if dbar == 0: return mp.mpf(0)
    w = [k*raw[k]/dbar for k in range(K+1)]

    def h(z):
        return sum(w[k]*(1-(1-z)**(k-1)) for k in range(1, K+1)) - z

    def dh(z):
        # h'(z) = sum_{k>=2} w_k (k-1)(1-z)^{k-2} - 1  (k=1 项为 0)
        return sum(w[k]*(k-1)*(1-z)**(k-2) for k in range(2, K+1)) - 1

    if dh(mp.mpf(0)) <= 0: return mp.mpf(0)
    if dh(mp.mpf(1)) >= 0: return mp.mpf(1)
    lo, hi = mp.mpf(0), mp.mpf(1)          # h' 递减: 定位峰值
    for _ in range(it):
        mid = (lo+hi)/2
        if dh(mid) > 0: lo = mid
        else: hi = mid
    z_pk = (lo+hi)/2
    if h(z_pk) <= 0: return z_pk
    lo, hi = z_pk, mp.mpf(1)               # h 在 [z_pk,1] 递减: 定位最大根
    for _ in range(it):
        mid = (lo+hi)/2
        if h(mid) > 0: lo = mid
        else: hi = mid
    return (lo+hi)/2

def core_after(mu, keep, K):
    # keep[k] in [0,1] kept fraction of degree k. Returns new core density array.
    A = sum(k*mu[k]*keep[k] for k in range(K+1))
    dbar = sum(k*mu[k] for k in range(K+1))
    if A == 0 or dbar == 0: return [mp.mpf(0)]*(K+1)
    z = A/dbar
    raw = [mp.mpf(0)]*(K+1)
    for j in range(K+1):
        if mu[j]*keep[j] == 0: continue
        row = binom_thin_row(j, z)
        for k in range(j+1):
            raw[k] += mu[j]*keep[j]*row[k]
    zeta = peel_msg(raw)
    out = [mp.mpf(0)]*(K+1)
    for j in range(K+1):
        if raw[j] == 0: continue
        row = binom_thin_row(j, zeta)
        for k in range(j+1):
            if k >= 2:
                out[k] += raw[j]*row[k]
    return out

def multiround(c, K=80, trace=False):
    rho = rho_of(c); lam = c*rho
    q = pois_pmf(lam, K); q[0]=q[1]=0
    mu = q[:]
    cost = mp.mpf(0)
    jtop = K
    while mu[jtop] == 0: jtop -= 1
    for J in range(jtop, 1, -1):
        keep = [mp.mpf(1)]*(K+1)
        for k in range(J, K+1): keep[k] = 0
        mn = core_after(mu, keep, K)
        mass = sum(mn)
        if mass <= mp.mpf('1e-40'):
            # terminal fractional class J: bisect theta so core mass hits 0 threshold
            def f(th):
                kp = [mp.mpf(1)]*(K+1)
                for k in range(J+1, K+1): kp[k]=0
                kp[J] = 1-th
                return sum(core_after(mu, kp, K))
            if f(1) > mp.mpf('1e-40'):
                th = mp.mpf(1)
            else:
                th = bisect(lambda t: f(t)-mp.mpf('1e-40'), 0, 1, 200)
            cost += sum(mu[J+1:]) + th*mu[J]
            if trace: print(f'   terminal J={J}, theta={float(th):.6f}, classmass={float(mu[J]):.3e}')
            return cost
        cost += sum(mu[J:])
        if trace: print(f'   round delete J>={J}: cost+={float(sum(mu[J:])):.3e}, residual mass={float(mass):.3e}')
        mu = mn
    return cost

def alpha_star(c):
    def g(a):
        H = -a*mp.log(a)-(1-a)*mp.log(1-a)
        return H-c*a*a/2+a*mp.log(c*a)+1/(2*c)
    return bisect(g, 1/c+mp.mpf('1e-20'), 1-mp.mpf('1e-20'), 400)

def Psi_const(c, K=120):
    rho = rho_of(c); lam=c*rho
    q = pois_pmf(lam, K); q[0]=q[1]=0
    r = c*rho*rho/2 - sum(q)
    acc = mp.mpf(0)
    for j in range(K,1,-1):
        w = (j-1)*q[j]
        if acc+w >= r:
            return sum(q[j+1:])+(r-acc)/(j-1)
        acc += w
    return sum(q)

def one_shot(dist, D, K):
    w = [dist[j]*j*(j-1) for j in range(K+1)]
    need = sum(w)-D
    if need <= 0: return mp.mpf(0)
    tail = [mp.mpf(0)]*(K+2)
    for j in range(K, -1, -1): tail[j]=tail[j+1]+w[j]
    J = None
    for jj in range(K,1,-1):
        if tail[jj] >= need: J=jj; break
    th = (need-tail[J+1])/w[J]
    return sum(dist[J+1:])+th*dist[J]

def u_new_const(c, K=120):
    rho=rho_of(c); lam=c*rho
    q=pois_pmf(lam,K)
    q3=q[3]; qge4=sum(q[4:]); S4=sum(j*q[j] for j in range(4,K+1))
    return q3/3+qge4/3+2*S4/3, (lam,q[2],q3,qge4,S4)

for c in [mp.mpf('1.04'), mp.mpf('1.05'), mp.mpf('1.06')]:
    print('='*70)
    print('c =', c)
    rho=rho_of(c); lam=c*rho
    K=120
    q=pois_pmf(lam,K); q[0]=q[1]=0
    ps=Psi_const(c,K)
    ast=alpha_star(c); lma=1-ast
    rc=c*rho*rho/2-sum(q)
    p=pois_pmf(c,K)
    u1=one_shot(p,c,K)
    print(f'  rho = {mp.nstr(rho,12)}  lambda = {mp.nstr(lam,12)}')
    print(f'  Psi   = {mp.nstr(ps,10)}')
    print(f'  1-a*  = {mp.nstr(lma,10)}  (a*={mp.nstr(ast,12)})')
    print(f'  r     = {mp.nstr(rc,10)}')
    print(f'  u1    = {mp.nstr(u1,10)}')
    us = multiround(c, K=80, trace=True)
    print(f'  u*    = {mp.nstr(us,10)}')
    un, det = u_new_const(c,K)
    print(f'  u_new = {mp.nstr(un,10)}  details lam,q2,q3,qge4,S4 = {[mp.nstr(x,8) for x in det]}')
    print(f'  ratios: u*/u_new = {mp.nstr(us/un,6)}, u_new/Psi = {mp.nstr(un/ps,6)}, r/u_new={mp.nstr(rc/un,6)}')
    # Poisson tail remainder at K
    print(f'  pois tail >=K+1 (lam): {mp.nstr(pois_tail(K,lam),4)}')
