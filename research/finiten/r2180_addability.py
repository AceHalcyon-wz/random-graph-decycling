# -*- coding: utf-8 -*-
"""R2180: exact addability probability of a pseudoforest set and a PROVED
pointwise sandwich  pi_cap(mu) <= pi_add(A) <= pi_ref(f(A);mu).

Setup: A has k vertices, tree components of sizes s_i, unicyclic components of
sizes u_j (sum s_i + sum u_j = k).  For G(n,c/n) an outside vertex v has
independent Poisson limits
  X_i ~ Pois(lam_i), lam_i = c s_i / n   (tree component i)
  Y_j ~ Pois(mu_j), mu_j   = c u_j / n   (unicyclic component j)
with sum lam_i + sum mu_j = c k / n = mu.
Put d = sum X_i + sum Y_j, t_S = #{i : X_i >= 1}; R2147-A(i)/R2177-A(ii):
v is addable iff Z := d - t_S <= 1.  The exact PGF of Z is
  G(z) = prod_i e^{-lam_i} (1 + (e^{lam_i z}-1)/z) * prod_j e^{mu_j(z-1)}.
Coefficient extraction at z=0 gives the EXACT closed form
  P[Z=0] = exp(-mu) prod_i (1+lam_i),
  P[Z=1] = P[Z=0] * ( sum_j mu_j + sum_i lam_i^2/(2(1+lam_i)) ),
  pi_add = exp(-mu) prod_i (1+lam_i) * (1 + mu q + S),
  mu q = sum_j mu_j = mu(1-f),  f = (sum s_i)/k,  S = sum_i lam_i^2/(2(1+lam_i)).
Theorem (proved in the R block): log(1+x) <= x - x^2/(2(1+x)) and e^S >= 1+S
imply  pi_add <= exp(-mu q)(1+mu q) = pi_ref(f;mu),  with equality iff S=0;
and d-t_S <= d gives  pi_add >= P[Pois(mu)<=1] = exp(-mu)(1+mu) = pi_cap(mu).

Verification here is by an INDEPENDENT numerical convolution of the exact
component distributions (not by the PGF formula), plus a random profile scan.

Output: decycling_results/finiten/r2180_addability.json
"""
import io
import json
import math
import os
import random

import mpmath as mp

mp.mp.dps = 40
BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2180_addability.json')
ZMAX = 80


def poisson_pmf(lam, K=ZMAX):
    return [float(mp.e**(-lam) * lam**m / mp.factorial(m)) for m in range(K + 1)]


def conv(a, b, K=ZMAX):
    out = [0.0] * (K + 1)
    for i, x in enumerate(a):
        if x == 0:
            continue
        for j, y in enumerate(b):
            if i + j > K:
                break
            out[i + j] += x * y
    return out


def pi_add_convolution(lams, mus):
    """independent path: build the law of Z by exact convolution."""
    dist = [1.0] + [0.0] * ZMAX
    for lam in lams:
        p = poisson_pmf(lam)
        # Z_i = X - 1[X>=1]
        g = [0.0] * (ZMAX + 1)
        g[0] = p[0] + p[1]
        for m in range(2, ZMAX + 1):
            g[m - 1] += p[m]
        dist = conv(dist, g)
    for lam in mus:
        dist = conv(dist, poisson_pmf(lam))
    return dist[0] + dist[1]


def pi_add_closed(lams, mus, mu, f):
    prod = 1.0
    S = 0.0
    for lam in lams:
        prod *= (1.0 + lam)
        S += lam * lam / (2.0 * (1.0 + lam))
    muq = mu * (1.0 - f)
    return math.exp(-mu) * prod * (1.0 + muq + S)


def pi_cap(mu):
    return math.exp(-mu) * (1.0 + mu)


def pi_ref(f, mu):
    x = mu * (1.0 - f)
    return math.exp(-x) * (1.0 + x)


random.seed(20261104)
rows = []
viol_lower = viol_upper = 0
for trial in range(400):
    mu = random.uniform(0.2, 6.0)
    f = random.uniform(0.0, 1.0)
    # component sizes proportional to lambda/mu with lam_i summing to mu*f
    ntree = random.randint(1, 5)
    nuni = random.randint(0, 3)
    raw = [random.random() for _ in range(ntree)]
    tot = sum(raw)
    lams = [mu * f * r / tot for r in raw]
    if nuni == 0:
        muq = mu * (1 - f)
        mus = [muq] if muq > 0 else []
    else:
        rw = [random.random() for _ in range(nuni)]
        mus = [mu * (1 - f) * r / sum(rw) for r in rw]
    # consistency: sum lam + sum mu = mu
    lam_sum, mu_sum = sum(lams), sum(mus)
    f_eff = lam_sum / (lam_sum + mu_sum) if lam_sum + mu_sum > 0 else 0.0
    assert abs(lam_sum + mu_sum - mu) < 1e-9
    conv_pi = pi_add_convolution(lams, mus)
    closed_pi = pi_add_closed(lams, mus, mu, f_eff)
    lo, hi = pi_cap(mu), pi_ref(f_eff, mu)
    if conv_pi < lo - 1e-9:
        viol_lower += 1
    if conv_pi > hi + 1e-9:
        viol_upper += 1
    rows.append(dict(mu=round(mu, 5), f=round(f_eff, 5), ntree=ntree,
                     nuni=nuni, pi_conv=round(conv_pi, 9),
                     pi_closed=round(closed_pi, 9),
                     absdiff=abs(conv_pi - closed_pi),
                     pi_cap=round(lo, 9), pi_ref=round(hi, 9),
                     sandwich_holds=bool(lo - 1e-9 <= conv_pi <= hi + 1e-9)))

# targeted equality cases
cases = []
for name, lams, mus, mu, f in [
    ('all-unicyclic', [], [2.6], 2.6, 0.0),
    ('all-small-trees', [0.02] * 100, [], 2.0, 1.0),
    ('half-giant-tree', [1.3], [1.3], 2.6, 0.5),
    ('half-20-small-trees', [0.065] * 20, [1.3], 2.6, 0.5),
]:
    cv = pi_add_convolution(lams, mus)
    cl = pi_add_closed(lams, mus, mu, f)
    cases.append(dict(name=name, pi_conv=cv, pi_closed=cl, absdiff=abs(cv - cl),
                      pi_cap=pi_cap(mu), pi_ref=pi_ref(f, mu),
                      sandwich_holds=bool(pi_cap(mu) - 1e-9 <= cv <= pi_ref(f, mu) + 1e-9)))

payload = dict(
    title='R2180 exact addability probability and the proved pointwise sandwich',
    pgf='G(z)=prod_i exp(-lam_i)(1+(exp(lam_i z)-1)/z) prod_j exp(mu_j(z-1))',
    closed_form='pi_add = exp(-mu) prod_i(1+lam_i) (1 + mu*q + S), '
                'S=sum_i lam_i^2/(2(1+lam_i)), mu*q=sum_j mu_j',
    proved_sandwich='pi_cap(mu)=exp(-mu)(1+mu) <= pi_add(A) <= '
                    'pi_ref(f(A);mu)=exp(-mu q)(1+mu q)',
    proof_ingredients=['log(1+x) <= x - x^2/(2(1+x)) (h(0)=0, h\'=x^2/(2(1+x)^2)>=0)',
                       'exp(S) >= 1+S',
                       'd - t_S <= d with d ~ Pois(mu) exact in the Poisson limit'],
    equality_condition='pi_add = pi_ref iff S=0 (all tree components o(n)); '
                       'pi_add = pi_cap iff no tree components',
    random_profiles=dict(n=len(rows), violations_lower=viol_lower,
                         violations_upper=viol_upper,
                         max_absdiff_closed_vs_convolution=max(r['absdiff'] for r in rows)),
    targeted_cases=cases,
    consequence='pointwise: Lambda_ref(f_k;c kappa_k) <= Lambda_k <= Lambda_cap(c kappa_k); '
                'combined with the telescoping identity this turns R2179-A(ii) '
                'into a rigorous necessary condition on the true tree-fraction profile',
    all_rows=rows,
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1)
print('random profiles =', len(rows), '| lower violations =', viol_lower,
      '| upper violations =', viol_upper,
      '| max |closed-convolution| =', payload['random_profiles']['max_absdiff_closed_vs_convolution'])
for c in cases:
    print('  %-24s pi_conv=%.8f pi_closed=%.8f pi_cap=%.8f pi_ref=%.8f sandwich=%s'
          % (c['name'], c['pi_conv'], c['pi_closed'], c['pi_cap'], c['pi_ref'],
             c['sandwich_holds']))
print('JSON ->', OUT)
