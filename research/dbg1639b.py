import numpy as np, time
p=lambda *a: print(*a,flush=True)
g=np.random.default_rng(1)
a=[1,2,3,4]
try:
    g.shuffle(a); p("shuffle list ok", a)
except Exception as e:
    p("shuffle list FAIL", type(e).__name__, e)
# CM rejection timing for n=12 d=4
import random
def attempt(n,d,rng):
    stubs=[]
    for v in range(n): stubs += [v]*d
    rng.shuffle(stubs)
    adj=[0]*n
    for i in range(0,len(stubs),2):
        u,v=stubs[i],stubs[i+1]
        if u==v or (adj[u]>>v)&1: return None
        adj[u]|=1<<v; adj[v]|=1<<u
    return adj
t=time.time(); tries=0
while True:
    tries+=1
    if attempt(12,4,g) is not None: break
    if tries>200000: p("200k tries, giving up"); break
p("tries=%d %.3fs"%(tries,time.time()-t))
