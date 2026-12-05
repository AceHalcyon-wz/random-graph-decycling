# -*- coding: utf-8 -*-
import math
def pred_table(d, ns):
    out=[]
    for n in ns:
        k=(d*n)//(2*d-2)
        if (2*d-2)*k!=d*n: continue
        m=n-k; dm=d*m
        p=(d-2)/(d-1)
        # u ~ Bin(d-1,p), idle/AB slots per A vertex
        def C(a,b):
            if b<0 or b>a: return 0
            return math.comb(a,b)
        def f(u):
            den=C(dm,d)
            P0=C(dm-u,d)/den
            P1=u*C(dm-u,d-1)/den
            return 1.0-P0-P1
        Efu=sum(C(d-1,u)*p**u*(1-p)**(d-1-u)*f(u) for u in range(0,d))
        hyp=sum(C(d-1,u)*p**u*(1-p)**(d-1-u)*f(u) for u in range(0,d))
        out.append((n,d,k,k*m*Efu, k*m*C(d,2)*( ( (d-2)/(d-1) if False else 0)) ))
    return out
def main():
    print("== E[AB] predicted from u ~ Bin(d-1,(d-2)/(d-1)) : exact hypergeom per cell ==")
    for d,ns in ((4,[12,15,18,24,30,36]),(3,[16,20,28]),):
        for n in ns:
            k=(d*n)//(2*d-2)
            if (2*d-2)*k!=d*n: continue
            m=n-k; dm=d*m
            p=(d-2)/(d-1)
            def C(a,b):
                if b<0 or b>a: return 0
                return math.comb(a,b)
            def f(u):
                den=C(dm,d); return 1.0-C(dm-u,d)/den-u*C(dm-u,d-1)/den
            Efu=sum(C(d-1,u)*p**u*(1-p)**(d-1-u)*f(u) for u in range(0,d))
            Eu2=sum(C(d-1,u)*p**u*(1-p)**(d-1-u)*u*(u-1) for u in range(0,d))
            approx=k*m*C(d,2)*Eu2/(dm*(dm-1))
            print("d=%d n=%2d k=%2d dm=%d  pred_exact=%.4f  pred_asymp=%.4f  lim=(d-2)^2/2=%.3f"%(d,n,k,dm,k*m*Efu,approx,(d-2)**2/2.0))
    print()
    print("== uncond AB1 from Hypergeom(dk,d,d) ==")
    for d,ns in ((4,[12,15,18,24,30]),(3,[16,20])):
        for n in ns:
            k=(d*n)//(2*d-2)
            if (2*d-2)*k!=d*n: continue
            m=n-k; dk=d*k
            tot=math.comb(dk,d)
            P=sum(math.comb(d,j)*math.comb(dk-d,d-j) for j in range(2,d+1))/tot
            print("d=%d n=%2d k=%2d  km*P=%.4f  (asymptote 2(d-1)^2/(d(d-2))=%.4f)"%(d,n,k,k*m*P,2*(d-1)**2/(d*(d-2))))
main()
