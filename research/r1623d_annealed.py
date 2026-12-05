# -*- coding: utf-8 -*-
# r1623d_annealed.py : crude annealed (independent-edge) second-moment exponent for independent-set counts
# of a random d-regular graph.  g(beta) = max_gamma [ phi(beta,gamma) - 2 psi(beta) ] ; a zero g(beta*)=0 is the
# predicted second-moment threshold.  Question: is beta* = b(d) = (d-2)/(2d-2) ?
import sys, math
sys.stdout.reconfigure(encoding='utf-8')
def H(x):
    if x <= 0.0 or x >= 1.0: return 0.0
    return -x*math.log(x) - (1-x)*math.log(1-x)
def psi(beta, d):
    return H(beta) + (d/2.0)*math.log(1-beta*beta)
def gfun(beta, d, ngrid=4001):
    best = -1e9; barg = 0.0
    for i in range(1, ngrid+1):
        gam = i/ngrid
        q = (1-gam)*beta/(1-beta)
        if q >= 1.0: continue
        edgeA = gam*(1-gam)*beta/(1-beta)
        if edgeA >= 1.0: continue
        pairH = H(beta) + beta*H(gam) + (1-beta)*H(q)
        prob = (d/2.0)*math.log(1-beta*beta) + beta*d*math.log(1-edgeA) + ((1-2*beta)*d/2.0)*math.log(1-q*q)
        val = pairH + prob - 2*psi(beta,d)
        if val > best: best = val; barg = gam
    return best, barg
for d, bt in ((4, 1.0/3.0), (3, 0.25)):
    print("=== d =", d, " b(d) =", bt)
    print("  beta     g(beta)      argmax_gamma   psi(beta)")
    prev = None
    for j in range(1, 45):
        beta = j/100.0
        g, gam = gfun(beta, d)
        mark = ""
        if prev is not None and prev[0]*g < 0: mark = "  <-- ZERO between %.2f and %.2f" % (prev[1], beta)
        print("  %.3f  %+0.6f   gamma*=%.4f   psi=%+0.4f%s" % (beta, g, gam, psi(beta,d), mark))
        prev = (g, beta)
