# -*- coding: utf-8 -*-
# r1602a_phi2.py : (A4) e(R)-stratified two-copy rate ansatz vs engine data.
# Model (R1601 verdict: decomposition variable = e(R), the R-block cyclomatic
# constraint):
#   p(r)  = SUM_{eR} P[e(R)=eR] * P1(eR)*P2(eR)          (independence given eR)
#   p0    = SUM_{eR} P[e(R)=eR] * P1(eR)                  (marginal)
#   rho(r) = p(r)/p0^2
# with P1(eR) := P[A1 pf | e(R)=eR] etc. taken MEASURED from the fixed-pair
# run (r1601b). Validation: does measured rho reproduce 0.174? If the
# conditional-independence-given-eR model OVER-predicts rho, the residual
# 0.17-0.35 bucket suppression is interaction beyond eR.
from math import prod

# measured from r1601b_cond2.json (n=12,d=4,k=8,r=5)
by_eR = {
  1: dict(n=569,   P1=0.05448, P2=0.09315, Pjoint=0.0017575),
  2: dict(n=9625,  P1=0.019429,P2=0.063169,Pjoint=0.00020779),
  3: dict(n=59478, P1=0.0079357,P2=0.034719,Pjoint=0.0),
  4: dict(n=330321,P1=0.0015924,P2=0.0089519,Pjoint=0.0),
}
# merge eR>=5 and eR=0 into nearest (tiny buckets); use raw measured marginals
P1 = 0.00304; P2 = 0.0142125; Pjoint = 7.5e-6
rho_measured = Pjoint/(P1*P2)
print(f'measured: P1={P1} P2={P2} Pjoint={Pjoint} rho={rho_measured:.3f}')

# conditional-independence-given-e(R) prediction:
num = 0.0; den = 0.0; Ntot = sum(v['n'] for v in by_eR.values())
for eR, v in by_eR.items():
    w = v['n']/Ntot
    num += w * v['P1'] * v['P2']
    den += w * v['P1']
p0_model = den
rho_model = num/(p0_model*p0_model)
print(f'e(R)-stratified independence model: p0={p0_model:.5f} (meas {P1:.5f}), '
      f'p(r)={num:.2e} (meas {Pjoint:.2e}), rho_model={rho_model:.3f}')
print(f'ratio rho_model/rho_measured = {rho_model/rho_measured:.2f}')
# per-bucket conditional rho (interaction beyond eR):
for eR, v in sorted(by_eR.items()):
    if v['P1'] > 0 and v['P2'] > 0:
        rb = v['Pjoint']/(v['P1']*v['P2'])
        print(f'  eR={eR}: bucket rho = {rb:.3f} (joint events={v["Pjoint"]*v["n"]:.1f})')
