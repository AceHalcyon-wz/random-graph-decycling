import importlib.util,time,os,sys
sys.path.insert(0,'research')
spec=importlib.util.spec_from_file_location('m','research/r1652_m3ext.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
for (d,n) in ((4,18),(4,21),(4,24),(3,20),(3,24)):
    k=d*n//(2*d-2); rng=m.Rng(1); adj,_=m.build_regular(n,d,rng)
    t0=time.time(); r=m.one_graph(adj,n,k); dt=time.time()-t0
    print('d%d n%d kc%d cost %.2fs E1=%.4f Xr=%d Xp=%d'%(d,n,k,dt,r[0],r[3],r[4]))
