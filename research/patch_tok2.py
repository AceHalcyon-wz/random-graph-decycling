
p='research/r1627_tokens.py'
s=open(p,encoding='utf-8').read()
anchor="    json.dump("
assert s.count(anchor)==1, s.count(anchor)
add=open('research/_add.py',encoding='utf-8').read()
s=s.replace(anchor, add+anchor)
open(p,'w',encoding='utf-8').write(s)
print('patched')
