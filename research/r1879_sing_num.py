# r1879_sing_num.py : numeric branch-point analysis (mpmath) -> A_j, B_j constants
import mpmath as mp, json
mp.mp.dps = 40

def taylor(f, n):
    return mp.taylor(f, 0, n)

def smul(a, b, N):
    c=[mp.mpf(0)]*(N+1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if i+j>N: break
                if y: c[i+j]+=x*y
    return c

def sadd(a,b,N):
    return [a[i]+b[i] for i in range(N+1)]

def sscale(a,s,N):
    return [x*s for x in a]

def main():
    out={}
    for d in (3,4,5,6):
        N=10
        xs = mp.mpf(2**d)*(mp.mpf(1))/( (d-2) ) * 1  # placeholder
        # x(eps) = B 2^d/(1+B)^{d-1}, B=(1-eps)/(d-2)
        def Bf(e): return (1-e)/(d-2)
        def xf(e): return Bf(e)*2**d/(1+Bf(e))**(d-1)
        x0 = xf(mp.mpf(0))
        def uf(e): return 1 - xf(e)/x0
        cu = taylor(uf, N)          # u(eps) = sum cu[n] eps^n
        # invert: eps(w) = sum a_n w^n with u(eps(w)) = w^2
        a=[mp.mpf(0)]*(N+1)
        # a1 from cu[2]*a1^2 = 1
        a[1] = 1/mp.sqrt(cu[2])
        for n in range(2, N+1):
            # coefficient of w^n in u(eps(w)) = cu[2]*(2 a1 a_n) + R
            # compute u(eps(w)) truncated at w^n with a_n = 0, then solve
            aw=[0]*(N+1); aw[1]=1
            pol=[mp.mpf(0)]*(N+1); pol[0]=1
            # build u(eps(w)) by series in eps of eps(w): u = sum cu[m] eps(w)^m
            epsW=[a[i] for i in range(n)]+[0]*(N+1-n)
            pw=[mp.mpf(1)]+[mp.mpf(0)]*N
            tot=[mp.mpf(0)]*(N+1)
            for m in range(1, N+1):
                pw = smul(pw, epsW, N)
                if cu[m]:
                    tot = sadd(tot, sscale(pw, cu[m], N), N)
            rhs = mp.mpf(0) if n!=2 else mp.mpf(1)
            a[n] = (rhs - tot[n])/(2*cu[2]*a[1])
        epsW=[a[i] for i in range(N+1)]
        # eps^{-1/2} series
        z=[mp.mpf(0)]*(N+1)
        for i in range(1,N+1): z[i]=a[i]/a[1]
        z[0]=mp.mpf(0)
        # (1+z)^{-1/2}
        w_ser=[mp.mpf(1)]+[mp.mpf(0)]*N
        bin=[mp.mpf(1)]
        for i in range(1,N+1): bin.append(bin[-1]*(mp.mpf(-1)/2-(i-1))/i)
        acc=[mp.mpf(1)]+[mp.mpf(0)]*N
        pw=[mp.mpf(1)]+[mp.mpf(0)]*N
        for m in range(1,N+1):
            pw=smul(pw,z,N)
            acc=sadd(acc,sscale(pw,bin[m],N),N)
        ehalf=[mp.mpf(0)]*(N+1)   # eps^{-1/2} = a1^{-1/2} w^{-1} acc(w)
        s=a[1]**(mp.mpf(-1)/2)
        for i in range(0,N+1): ehalf[i]=s*acc[i]
        rows={}
        for j in (0,1,2,3,4):
            def Sj(e):
                return (d-1)**j * (1-e)**j * (d-1-e)**(-j+mp.mpf(1)/2) * (d-2)**(mp.mpf(-1)/2)
            cS=taylor(Sj,N)
            pw=[mp.mpf(1)]+[mp.mpf(0)]*N
            SW=[mp.mpf(0)]*(N+1)
            for m in range(0,N+1):
                if m>0: pw=smul(pw,epsW,N)
                if cS[m]: SW=sadd(SW,sscale(pw,cS[m],N),N)
            fw=smul(SW,ehalf,N)   # f_j = sum fw[i] w^{i-1}
            rows[j]=fw
        # coefficient X_p = [x^k] u^{(2p-1)/4}
        def coef(p, k, xs):
            alpha = mp.mpf(2*p-1)/4     # f = sum c_p u^{alpha_p}, alpha_p = (2p-1)/4? need care
            return None
        # f_j = sum_{i>=0} fw[i] w^{i-1} = sum_i fw[i] u^{(i-1)/2}
        # so exponent of u: (i-1)/2 for i>=0  (i=0 -> u^{-1/2}?? no: w^{-1}=u^{-1/2})
        # careful: w = sqrt(u); w^{i-1} = u^{(i-1)/2}; i=0 -> u^{-1/2} -> [x^k] ~ k^{-3/2}?? that contradicts
        A={}
        for j in (0,1,2,3,4):
            fw=rows[j]
            print("d=%d j=%d fw[0..5]=%s"%(d,j,[mp.nstr(fw[i],10) for i in range(6)]))
            A[j]=fw
        out[d]=dict(fw={str(j):[mp.nstr(rows[j][i],20) for i in range(N+1)] for j in rows})
    json.dump(out, open("logs/r1879_sing_num.json","w"), indent=1)
main()
