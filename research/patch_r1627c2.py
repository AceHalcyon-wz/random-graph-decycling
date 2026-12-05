
p='research/r1627b_mode_d.py'
s=open(p,encoding='utf-8').read()
old="    res=dict(n=n,G=len(rows),secs=time.time()-t0,rows=rows)"
assert old in s
s=s.replace(old,"    res=dict(n=n,d=d,G=len(rows),secs=time.time()-t0,rows=rows)")
open(p,'w',encoding='utf-8').write(s)

p='research/r1627c_modeanalysis.py'
s=open(p,encoding='utf-8').read()
old="""        d=r.get('d',4)"""
assert old in s
s=s.replace(old,"""        d=r.get('d') or (3 if '_d3_' in p else 4)""")
# fix joint fit: use weighted fit of log|a| only when all a same sign and se>0
open(p,'w',encoding='utf-8').write(s)
print('ok')
