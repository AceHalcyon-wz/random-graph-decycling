import random, itertools
from fractions import Fraction
exec(open('research/r1568b_nullspace.py').read().split('random.seed')[0])

def runb(tag, graphs):
    rows=[symvec(type_matrix(*g)) for g in graphs]
    basis,rank=nullspace(rows,15)
    print('===',tag,'graphs',len(graphs),'rank',rank,'nulldim',len(basis))
    lab=[]
    for i in range(5):
        for j in range(i,5):
            lab.append(TP[i]+'|'+TP[j])
    for b in basis:
        ints=[int(x) for x in b]
        # scale to integers
        from math import gcd
        g=0
        for x in ints: g=gcd(g,abs(x))
        if g>1: ints=[x//g for x in ints]
        terms=[(lab[k],ints[k]) for k in range(15) if ints[k]!=0]
        print('  REL:', ', '.join('%s:%d'%t for t in terms))
    return basis

random.seed(999)
def rand_graph(n,m):
    allE=[(i,j) for i in range(n) for j in range(i+1,n)]
    random.shuffle(allE)
    return allE[:m]
def all_graphs(n,m):
    allE=[(i,j) for i in range(n) for j in range(i+1,n)]
    return [list(c) for c in itertools.combinations(allE,m)]
terms=(0,1,2)
runb('BOUNDARY n=5 m=6 (all 210)',[(5,e,terms) for e in all_graphs(5,6)])
runb('m=2n-5: n=5 m=5 (all 252)',[(5,e,terms) for e in all_graphs(5,5)])
runb('m=2n-3: n=5 m=7',[(5,e,terms) for e in all_graphs(5,7)][:120])
runb('m=2n-2: n=5 m=8',[(5,e,terms) for e in all_graphs(5,8)][:120])