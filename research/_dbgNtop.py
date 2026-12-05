import os, importlib.util
BASE='research'
spec=importlib.util.spec_from_file_location('rr',os.path.join(BASE,'r1531a_Rrec.py'))
rr=importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
src=open(os.path.join(BASE,'r1551i_id.py'),encoding='utf-8').read().split("tot=0; idc=0")[0]
src=src.replace("os.path.abspath(__file__)","os.path.abspath('research/_x.py')")
g={}; exec(compile(src,'x','exec'),g)
check=g['check']; conn=g['conn']
pairs=[(i,j) for i in range(5) for j in range(i+1,5)]
fail=0
for mask in range(1,1<<len(pairs)):
    E=[pairs[k] for k in range(len(pairs)) if mask>>k&1]
    if not conn(5,E): continue
    s=check(5,E)
    if s['Ntop']!=s['surp']-s['defc']:
        fail+=1
        if fail<=6: print(E,s)
print('fails',fail)
