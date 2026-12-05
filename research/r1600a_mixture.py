# -*- coding: utf-8 -*-
# r1600a_mixture.py : (A4) shared-RR-density mixture ansatz — construction and
# falsification test. Model: p(r) = E_{N_RR}[P_pf(mu1(N)) * P_pf(mu2(N))],
# mu_i(N) = induced mean degree of A_i given N_RR realized (budget arithmetic
# under CM(d)); P_pf from the psi-rate machinery P_pf(k,mu) ~ exp(-k*psi(mu))
# with psi(lam) = lam/2 - log lam - 1/(2lam)  (lam >= 1; R1070).
# Question: does the model reproduce the observed CENTER suppression
# rho_center ~ 0.53-0.62 (n=12..21)? Log-convexity argument predicts rho >= 1.
import math

def psi(lam):
    return lam/2 - math.log(lam) - 1/(2*lam)

def P_pf(k, mu):
    # pseudoforest probability rate model for induced subgraph on k vertices
    # with mean internal degree mu (valid lam>=1; clamp below 1 to ~forest-ish)
    lam = max(mu, 1e-9)
    if lam < 1:
        return math.exp(-k*(lam*0 - 0.0))  # subcritical: pf w.p. ~ exp(-small); use series-free crude clamp
    return math.exp(-k*psi(lam))

def mu_and_var_NRR(n, d, k, r):
    # CM(d): N_RR = edges within R (r vertices, dr stubs). Mean and var.
    dr = d*r
    dn = d*n
    mean = dr*(dr-1)/(2*(dn-1))
    var = dr*(dr-1)/(2*(dn-1)) * (1 - (dr-1)/(dn-1)) + (dr*(dr-1)*(dr-2)*(dr-3))/(4*(dn-1)*(dn-3))*0  # crude: binomial-ish
    var = mean*(1-mean/max(1,dr/2)) + mean  # overdispersion; use mean*1.5 fallback
    return mean, var

def rho_mixture(n, d, k, r, nsamp=40001, zmax=4):
    mRR, vRR = mu_and_var_NRR(n,d,k,r)
    sd = math.sqrt(max(vRR,1e-12))
    # budget: total A1-internal stub-endpoints dk; internal edges e1 = N_RR + (rest internal)
    # conditional expectation of e1 given N_RR: remaining (dk - 2N_RR) stubs of A1 pair
    # internally w.p. (dk - 2N - 1)/(dn - 2N - 1) each
    acc = 0.0
    for i in range(nsamp):
        z = -zmax + 2*zmax*i/(nsamp-1)
        w = math.exp(-0.5*z*z)
        NRR = max(0.0, mRR + sd*z)
        # e1 | NRR (mean-field):
        dk1 = d*k; dn1 = d*n
        e1 = NRR + 0.5*(dk1 - 2*NRR)*max(0.0,(dk1 - 2*NRR - 1)/(dn1 - 2*NRR - 1))
        mu1 = 2*e1/k
        e2 = e1  # symmetric
        acc += w * P_pf(k, mu1)**2
    norm = sum(math.exp(-0.5*(-zmax + 2*zmax*i/(nsamp-1))**2) for i in range(nsamp))
    p = acc/norm
    # marginal: NRR at its mean
    dk1 = d*k
    e1m = mRR + 0.5*(dk1-2*mRR)*max(0.0,(dk1-2*mRR-1)/(d*n-2*mRR-1))
    p0 = P_pf(k, 2*e1m/k)
    return p/(p0*p0)

def main():
    print('observed center rho (R1596, d=4, k=2n/3): n12 0.535 n15 0.549 n18 0.568 n21 0.618')
    for n in (12,15,18,21,30,60,120,240,1200,12000):
        d=4; k=2*n//3
        rstar = round(k*k/n)
        rho = rho_mixture(n,d,k,rstar)
        print(f'n={n} k={k} r*={rstar}: mixture-ansatz rho_center = {rho:.3f}')

if __name__=='__main__':
    main()
