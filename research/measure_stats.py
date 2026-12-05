import sys,time,importlib
sys.path.insert(0,'research'); sys.stdout.reconfigure(encoding='utf-8')
m=importlib.import_module('r1632a_stats')
for n,G in [(39,4),(48,2),(51,2)]:
    t0=time.time(); res=m.run(n,G,999000+n,4,800,None); dt=time.time()-t0
    print('n=%d G=%d %.2f s total -> %.2f s/graph'%(n,G,dt,dt/G))