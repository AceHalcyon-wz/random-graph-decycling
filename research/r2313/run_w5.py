import sys
sys.path.insert(0,'research/r2313')
from matching_cert import certify
H=[(0,1),(0,2),(0,3),(0,4),(0,5),(1,2),(2,3),(3,4),(4,5),(5,1)]
r=certify(H,6,verbose=True)
print('W5','OK' if r['ok'] else 'FAIL',r['global'],'perdeg',r['per_degree'])
