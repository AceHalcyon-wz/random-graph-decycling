
# -*- coding: utf-8 -*-
# R1582-E: test hypothesis  Sum_pairs S_both(Ghat) = f(d) * S_both(G)  for non-terminal z of degree d
import itertools, random, collections, fractions
exec(open('research/r1582d_pair.py').read().split('random.seed(11)')[0])

def randm(n,seed):
    random.seed(seed); m=2*n-4
    allE=[(i,j) for i in range(n) for j in range(i+1,n)]
    return random.sample(allE,m)

ratios=collections.defaultdict(collections.Counter)
zeroG=collections.Counter(); zeroTOT=collections.Counter()
samples=collections.defaultdict(list)
for trial in range(400):
    n=random.choice([6,7,8]); E=randm(n,9000+trial)
    deg=collections.Counter()
    for (u,v) in E: deg[u]+=1; deg[v]+=1
    zs=[z for z in range(3,n) if deg[z]>=2]
    if not zs: continue
    z=random.choice(zs)
    rG=Sboth(n,E); tot,pairs,d=pairsum(n,E,z)
    uG,vG=uv(rG); uT,vT=uv(tot)
    if (uG,vG)==(0,0):
        zeroG[d]+=1
        if (uT,vT)!=(0,0): samples[('Gzero',d)].append((uv(rG),uv(tot)))
    elif (uT,vT)==(0,0):
        zeroTOT[d]+=1; samples[('TOTzero',d)].append((uv(rG),uv(tot),n))
    else:
        # both nonzero: check ratio (v proportional too)
        ratios[d][(fractions.Fraction(uT,uG), fractions.Fraction(vT,vG))]+=1
        if len(samples[('ratio',d)])<3: samples[('ratio',d)].append((n,d,uv(rG),uv(tot)))
print('ratio distribution per d:')
for d in sorted(ratios): print(' d=%d'%d, dict(ratios[d]), 'zeroG',zeroG[d],'zeroTOT',zeroTOT[d])
print('G=0 but TOT!=0 samples', samples[('Gzero',5)][:3], samples[('Gzero',4)][:3])
print('TOT=0 but G!=0 samples', [samples[('TOTzero',d)][:2] for d in sorted(zeroTOT)])
print('ratio samples', [samples[('ratio',d)][:2] for d in sorted(ratios)])
