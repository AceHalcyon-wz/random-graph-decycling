"""R1953: correct type-resolved cone transfer.  Forest of H' + spoke set M (spoke endpoints,
at most one per component; two marked components would merge through z).  Final type = join of
tau(F') merging all marked blocks.  Verified 80/80 against the engine (|Y|<=3, arbitrary T_y)."""
import sys, itertools, random
sys.path.insert(0, 'research/finiten')
from type_engine import five_types

def canon(p):
    m = {}; o = []
    for x in p:
        if x not in m: m[x] = len(m)
        o.append(m[x])
    return tuple(o)

def padd(a, b):
    L = max(len(a), len(b)); return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(L)]

def pshift(a, k): return [0] * k + a

def indep(part, T): return len({part[s] for s in T}) == len(T)

def join(part, T):
    if len(T) <= 1: return tuple(part)
    labs = {part[s] for s in T}; lab = part[min(T)]
    return tuple(lab if part[i] in labs else part[i] for i in range(len(part)))

def cone_typed(T_list):
    states = {}
    for mask in range(8):
        marks = frozenset(i for i in range(3) if (mask >> i) & 1)
        states[((0, 1, 2), marks)] = [0] * len(marks) + [1]
    for T in T_list:
        new = {}
        for (part, marks), w in states.items():
            yblock = max(part) + 1
            np1 = tuple(list(part) + [yblock])
            new[(np1, marks)] = padd(new.get((np1, marks), []), w)
            new[(np1, marks | {yblock})] = padd(new.get((np1, marks | {yblock}), []), pshift(w, 1))
            T2 = sorted(T)
            for k in range(1, len(T2) + 1):
                for S in itertools.combinations(T2, k):
                    if not indep(part, S): continue
                    labs = {part[s] for s in S}
                    nmarked = sum(1 for m in labs if m in marks)
                    if nmarked >= 2: continue
                    jp = join(part, S)
                    other = frozenset({m for m in marks if m not in labs})
                    lab = jp[min(S)]
                    wS = pshift(w, k)
                    if nmarked == 0:
                        new[(jp, other)] = padd(new.get((jp, other), []), wS)
                        new[(jp, other | {lab})] = padd(new.get((jp, other | {lab}), []), pshift(wS, 1))
                    else:
                        new[(jp, other | {lab})] = padd(new.get((jp, other | {lab}), []), wS)
        states = new
    keys = [(0, 1, 2), (0, 0, 1), (0, 1, 1), (0, 1, 0), (0, 0, 0)]
    res = [[] for _ in range(5)]
    for (part, marks), w in states.items():
        q = list(part)
        labs = [part[i] for i in range(len(part)) if part[i] in marks]
        if labs:
            target = min(labs)
            q = tuple(target if part[i] in marks else part[i] for i in range(len(part)))
        res[keys.index(canon(q[:3]))] = padd(res[keys.index(canon(q[:3]))], w)
    return res

if __name__ == '__main__':
    rng = random.Random(101)
    subs = [(0,), (1,), (2,), (0, 1), (0, 2), (1, 2), (0, 1, 2)]
    bad = tot = 0
    for _ in range(80):
        T_list = [rng.choice(subs) for _ in range(rng.randint(1, 3))]
        edges = []; n = 4
        for s in (0, 1, 2): edges.append((3, s))
        for T in T_list:
            v = n; n += 1
            edges.append((3, v))
            for s in T: edges.append((s, v))
        if len(edges) > 15: continue
        en = [[int(x) for x in p] for p in five_types(n, edges, 0, 1, 2)]
        pred = cone_typed(T_list)
        tot += 1
        for j in range(5):
            a = en[j]
            while a and a[-1] == 0: a.pop()
            b = pred[j]
            while b and b[-1] == 0: b.pop()
            if a != b:
                bad += 1; break
    print('cone typed transfer:', tot - bad, '/', tot)
