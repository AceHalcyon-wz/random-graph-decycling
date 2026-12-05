"""R1994: straddling pairs at a cut vertex.

G = blocks glued at a cut vertex v.  e = uv in B1, f = vw in B2 (different blocks).
Claim: Delta_ef = 0 (independence of blocks), hence Phi(G,g) = 0 for every g.
Also: same-block pairs with extra blocks attached (R1984-A consistency).
"""
import sys, random
sys.path.insert(0, '.')
from boundary_1992 import Z, Rst
from twosum_split_1992 import bracket, strip
from b_c_structure import pmul, padd, psub

def glue_at_vertex(n1, e1, n2, e2, v1=0, v2=0):
    mp = {v2: v1}
    for i in range(n2):
        if i != v2:
            mp[i] = n1 + len(mp) - 1
    edges = list(e1) + [(mp[a], mp[b]) for (a, b) in e2]
    return n1 + n2 - 1, edges

def rand_block(rng, nlo=3, nhi=5):
    n = rng.randint(nlo, nhi)
    e = []
    for v in range(1, n):
        e.append((rng.randrange(v), v))
    for _ in range(rng.randint(0, n)):
        a = rng.randrange(n); b = rng.randrange(n)
        if a == b:
            continue
        if (a, b) in e or (b, a) in e:
            continue
        e.append((a, b))
    return n, e

def main():
    rng = random.Random(8642)
    tot = nz = 0
    ex = []
    for trial in range(150):
        n1, e1 = rand_block(rng)
        n2, e2 = rand_block(rng)
        # glue at vertex 0 of each
        nG, eG = glue_at_vertex(n1, e1, n2, e2)
        off = len(e1)
        at_v0 = [i for i, (a, b) in enumerate(e1) if a == 0 or b == 0]
        at_v0_2 = [j for j, (a, b) in enumerate(e2) if a == 0 or b == 0]
        if not at_v0 or not at_v0_2:
            continue
        ie = rng.choice(at_v0)
        jf = off + rng.choice(at_v0_2)
        m = len(eG)
        cand = [k for k in range(m) if k not in (ie, jf)]
        if len(cand) < 1:
            continue
        for kg in cand:
            Phi = bracket(nG, eG, ie, jf, kg)
            tot += 1
            if any(x != 0 for x in Phi):
                nz += 1
                if len(ex) < 4:
                    ex.append((n1, e1, n2, e2, ie, jf, kg, strip(list(Phi))[:10]))
    print('straddling pair at cut vertex: cases', tot, 'nonzero Phi', nz)
    for e in ex:
        print(' nonzero:', e)

if __name__ == '__main__':
    main()
