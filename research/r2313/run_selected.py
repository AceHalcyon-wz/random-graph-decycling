import sys
sys.path.insert(0,'research/r2313')
from matching_cert import certify
named={
 'prism': ([(0,1),(1,2),(2,0),(3,4),(4,5),(5,3),(0,3),(1,4),(2,5)],6),
 'K5': ([(i,j) for i in range(5) for j in range(i+1,5)],5),
}
for name,(H,nv) in named.items():
    r=certify(H,nv,verbose=True)
    print(name,'OK' if r['ok'] else 'FAIL',r['global'],'perdeg',r['per_degree'])
