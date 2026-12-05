import sys,time
sys.path.insert(0,"research")
sys.argv=["x"]
import importlib.util
spec=importlib.util.spec_from_file_location("M","research/r1639a_swapint.py")
M=importlib.util.module_from_spec(spec); spec.loader.exec_module(M)
p=lambda *a: print(*a,flush=True)
rng=M.Rng(1)
t=time.time(); adj,E=M.build_regular(12,4,rng,800); p("build %.2fs edges=%d"%(time.time()-t,len(E)))
t=time.time(); r=M.scan(adj,12,4); p("scan %.2fs %s"%(time.time()-t,r))
t=time.time(); p("rings %.2fs %s"%(time.time()-t,M.rings(adj,12)))
t=time.time(); p("eig %.2fs %s"%(time.time()-t,M.eig(adj,12)))
