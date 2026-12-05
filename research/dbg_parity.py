import re,sys
sys.stdout.reconfigure(encoding='utf-8')
src=open('research/gen_r1631.py',encoding='utf-8').read()
cut=src.index("body=re.sub")
head=src[:cut].replace("assert txt.count('$')%2==0, nm","pass")
g={}
exec(compile(head,'gen','exec'),g)
P=g['P']
cum=0
for i,piece in enumerate(P):
    d=piece.count('$'); cum+=d
    print(i,'len',len(piece),'d',d,'cum',cum)
# locate first unbalanced within body: walk chars, track open state, print context when odd cycles
body=''.join(P)
pos=[m.start() for m in re.finditer(r'\$',body)]
print('total',len(pos))
for k in range(0,len(pos),2):
    pass
# print paired segments with odd lengths to spot wrong pairing: show each pair's content first 30 chars
for k in range(0,len(pos)-1,2):
    seg=body[pos[k]+1:pos[k+1]]
    if len(seg)>60: print('LONG pair',k,repr(seg[:70]))
print('last segment if odd:', repr(body[pos[-1]:pos[-1]+30]) if len(pos)%2 else 'even')
